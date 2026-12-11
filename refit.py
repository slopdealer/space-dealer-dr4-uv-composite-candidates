"""Repeat the complete model selection for AS-050. Requires NumPy."""
import csv
from itertools import combinations_with_replacement, islice
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent/"tables"


def read(name):
    with (BASE/(name+".csv")).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def refit(ordinary):
    rows = [r for r in read("xp") if not ordinary or r["group"]!="WD"]
    ref = [r for r in rows if r["role"]=="template"]
    candidates = [r for r in rows if r["role"]=="target"]
    truth = read("ordinary_only" if ordinary else "fits")
    train = [410,430,450,470,590,610,630,650,770,790,810,930,950,970]
    test = [510,530,550,690,710,730,850,870,890]
    k = len(train)
    def spectra(items):
        return np.array([[float(r["nm"+str(w)])*(100/float(r["parallax"]))**2
                          for w in train+test] for r in items])
    templates,targets = spectra(ref),spectra(candidates)
    expected = targets[:,:k].mean(1)
    targets /= expected[:,None]
    for order in (1,2,3):
        grid = combinations_with_replacement(range(len(ref)),order)
        results = [None]*len(targets)
        while True:
            block = list(islice(grid,4096))
            if not block:
                break
            model = templates[np.array(block)].sum(1)
            lum = model[:,:k].mean(1)
            model /= lum[:,None]
            for i,target in enumerate(targets):
                loss = np.mean((model[:,:k]-target[:k])**2,axis=1)+(.125*np.log10(expected[i]/lum))**2
                j = loss.argmin()
                if results[i] is None or loss[j]<results[i][0]:
                    ids = "+".join(ref[m]["source_id"] for m in block[j])
                    rms = np.sqrt(np.mean((target[k:]-model[j,k:])**2))
                    results[i] = loss[j],ids,rms
        for c,(_,ids,rms) in zip(candidates,results):
            row, = [r for r in truth if r["source_id"]==c["source_id"] and int(r["order"])==order]
            if ids!=row["components"] or abs(rms-float(row["held_rms"]))>1e-6:
                raise ValueError((c["source_id"],order,ids,rms,row["components"]))
            print("main sequence only" if ordinary else "full grid",c["source_id"],order,round(rms,6))


if __name__=="__main__":
    refit(False)
    refit(True)
    print("All 18 fits reproduced.")
