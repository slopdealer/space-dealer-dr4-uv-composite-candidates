"""Reproduce AS-050 from the included measurements and check live archives.

Python 3.10 or later. Pass --offline for the included tables alone.
A network failure never counts as a successful check.
"""
import csv
import hashlib
import json
import math
import sys
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ESA = "https://gea.esac.esa.int/tap-server/tap/sync"
PS1 = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
UV = "II/335/galex_ais"
IR = "II/246/out"


def require(ok, description):
    if not ok:
        raise ValueError(description)


def table(name):
    with (ROOT/"tables"/(name+".csv")).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def check_files():
    files = json.loads((ROOT/"manifest.json").read_text(encoding="utf8"))["sha256"]
    require(len(files)>8,"incomplete manifest")
    for name, digest in files.items():
        require(hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name)


def replay():
    grid = {x["source_id"]:x for x in table("xp")}
    require(len(grid)==109,"XP sample")
    train = [410,430,450,470,590,610,630,650,770,790,810,930,950,970]
    hold = [510,530,550,690,710,730,850,870,890]
    def shape(ids):
        def flux(w):
            return sum(float(grid[i]["nm"+str(w)])/float(grid[i]["parallax"])**2 for i in ids)
        scale = sum(map(flux,train))/len(train)
        return [flux(w)/scale for w in hold]
    for name in ("fits","ordinary_only"):
        rows = table(name)
        require(len(rows)==9,"missing fits")
        for c in table("candidates"):
            sid = c["source_id"]
            values = {}
            for r in (v for v in rows if v["source_id"]==sid):
                ids = r["components"].split("+")
                n = int(r["order"])
                require(len(ids)==n and all(grid[i]["role"]=="template" for i in ids),"invalid components")
                families = sorted(grid[i]["group"] for i in ids)
                if name=="ordinary_only":
                    require("WD" not in families,"restricted library")
                elif n==2:
                    require(families==["WD","late_MS"],"two component families")
                rms = math.sqrt(sum((a-b)**2 for a,b in zip(shape([sid]),shape(ids)))/len(hold))
                require(abs(rms-float(r["held_rms"]))<1e-6,"held RMS "+sid)
                values[n] = rms
            require(set(values)=={1,2,3},"missing model order")
            if name=="fits":
                require(values[2]<.4*values[1],"improvement "+sid)
            else:
                require(min(values.values())>.15,"ordinary comparison "+sid)


def contrast():
    pairs = {x["source_id"]:x for x in table("optical")}
    require(len(pairs)==6 and len(table("candidates"))==3,"optical pairs")
    for c in table("candidates"):
        t,p = (pairs[c[k]] for k in ["source_id","peer_source_id"])
        def delta(ext):
            m = [float(t[b+ext])-float(p[b+ext]) for b in "griz"]
            return [x-y for x,y in zip(m,m[1:])]
        a,b = delta(""),delta("_sdss_mag")
        norm = lambda v: math.sqrt(sum(x*x for x in v))
        cosine = sum(x*y for x,y in zip(a,b))/(norm(a)*norm(b))
        require(abs(cosine-float(c["contrast_cosine"]))<.001 and cosine>.97,"direction")
        require(abs(norm(a)/norm(b)-float(c["contrast_norm_ratio"]))<.001,"amplitude")
        require(all(v[0]<0<v[1] and v[2]>0 for v in (a,b)),"signs")


def get(url,args,post=False):
    encoded = urllib.parse.urlencode(args)
    req = urllib.request.Request(url if post else url+"?"+encoded,
            data=encoded.encode() if post else None, headers={"User-Agent":"SpaceDealer-AS050/1.0"})
    with urllib.request.urlopen(req,timeout=50) as r:
        return r.read().decode("utf8")


def tap(query):
    raw = get(ESA,dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query),True)
    require(raw.startswith("source_id"),"unrecognised Gaia response")
    return list(csv.DictReader(raw.splitlines()))


def gaia():
    stars = {x["source_id"]:x for x in table("optical")}
    ids = ",".join(stars)
    for name,cols in [("gaia_source",["ra","dec","phot_g_mean_mag","parallax"]),
                      ("synthetic_photometry_gspc",[b+"_sdss_mag" for b in "griz"])]:
        result = tap("SELECT source_id,"+",".join(cols)+" FROM gaiadr4."+name+" WHERE source_id IN ("+ids+")")
        require({r["source_id"] for r in result}==set(stars),name+" identities")
        for r in result:
            for k in cols:
                require(abs(float(r[k])-float(stars[r["source_id"]][k]))<.00001,name+" "+k)
    candidates = table("candidates")
    cones = " OR ".join("1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.0025))".format(**c)
                        for c in candidates)
    for release in ("gaiadr3","gaiadr4"):
        result = tap("SELECT source_id FROM "+release+".gaia_source WHERE "+cones)
        require({r["source_id"] for r in result}=={r["source_id"] for r in candidates},"9 arcsec "+release)


def position(c,dt):
    dec = float(c["dec"])-dt*float(c["pmdec"])/3600000
    ra = float(c["ra"])-dt*float(c["pmra"])/(3600000*math.cos(math.radians(dec)))
    return ra,dec


def pan(c):
    ra,dec = position(c,5)
    cols = ["objID","raMean","decMean","nDetections"]+[b+"MeanPSFMag" for b in "griz"]+[b+"MeanPSFMagErr" for b in "griz"]
    response = get(PS1,dict(ra=ra,dec=dec,radius=3/3600,columns="["+",".join(cols)+"]"))
    near = [r for r in csv.DictReader(response.splitlines()) if 3600*math.hypot(
        (float(r["raMean"])-ra)*math.cos(math.radians(dec)),float(r["decMean"])-dec)<=1]
    require(len(near)==1 and int(near[0]["nDetections"])>=5,"PS1 match")
    for b in "griz":
        require(abs(float(near[0][b+"MeanPSFMag"])-float(c[b]))<.001,"PS1 magnitude")
        require(0<float(near[0][b+"MeanPSFMagErr"])<.10,"PS1 error")


def vizier(c,cat):
    ra,dec = position(c,10 if cat==UV else 17.5)
    fields = ("NUVmag,e_NUVmag,FUVmag,e_FUVmag,Nafl,Fafl,Nexf,Fexf" if cat==UV else
              "Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg,Cflg")
    args = {"-source":cat,"-c":f"{ra:.7f} {dec:+.7f}","-c.rs":66 if cat==UV else 5,
            "-out.add":"_r","-out":"RAJ2000,DEJ2000,"+fields}
    for host in ["vizier.idia.ac.za","vizier.cfa.harvard.edu","vizier.cds.unistra.fr"]:
        try:
            raw = get("https://"+host+"/viz-bin/asu-tsv",args)
            lines = [s for s in raw.splitlines() if s and not s.startswith("#")]
            if lines and lines[0].startswith("_r\t") and "#INFO\tError" not in raw:
                break
        except OSError:
            continue
    else:
        raise OSError("VizieR unavailable")
    rows = [x for x in csv.DictReader([lines[0],*lines[3:]],delimiter="\t")
            if float(x["_r"])<=(4 if cat==UV else 1)]
    require(len(rows)==1 and float(rows[0]["_r"])<=1,"positional match")
    r = rows[0]
    if cat==UV:
        require(all(int(r[k])==0 for k in ["Nafl","Fafl","Nexf","Fexf"]),"UV flags")
        for band in ["NUV","FUV"]:
            require(0<float(r["e_"+band+"mag"])<=.2,"UV error")
    else:
        require(r["Cflg"]=="000" and all(k in "AB" for k in r["Qflg"][:2]),"2MASS quality")
    for band in (["NUV","FUV"] if cat==UV else ["J","H"]):
        require(abs(float(r[band+"mag"])-float(c[band+"mag"]))<.002,band+" magnitude")


def main():
    jobs = [("file integrity",check_files,()),("optical contrasts",contrast,()),("held wavelengths",replay,())]
    if "--offline" not in sys.argv:
        jobs.append(("Gaia DR3 and DR4",gaia,()))
        for c in table("candidates"):
            jobs += [(cat+" "+c["source_id"],vizier,(c,cat)) for cat in [UV,IR]]
        jobs += [("PS1 "+c["source_id"],pan,(c,)) for c in table("optical")]
    failures = 0
    with ThreadPoolExecutor(4) as pool:
        work = {pool.submit(f,*args):name for name,f,args in jobs}
        for task in as_completed(work):
            try:
                task.result()
                print("PASS",work[task],flush=True)
            except Exception as exc:
                print("FAIL",work[task],str(exc)[:180],flush=True)
                failures += 1
    print(f"{len(jobs)-failures}/{len(jobs)} passed")
    return int(failures!=0)


if __name__=="__main__":
    sys.exit(main())
