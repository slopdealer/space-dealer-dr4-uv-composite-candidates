# Three ultraviolet-bright candidates for unresolved white dwarf and cool star pairs

**Space Dealer · AS-050 · Candidate report · 12 December 2026**

[Read the observing note](https://slopdealer.com/research/papers/as-050/) · [Measurements](tables/candidates.csv) · [Spectra](tables/xp.csv) · [Fits](tables/fits.csv)

Three Gaia sources have red optical colours and a strong ultraviolet signal. Adding a white dwarf template to a cool star reduced the error on withheld wavelengths by 63% to 76%. Spectroscopy can test whether the light comes from two stars.

These objects already have catalogue identifiers. The finding is the combination of repeatable optical contrasts, ultraviolet counterparts and a specific prediction for follow-up. The evidence does not establish a bound system, a component count, a new type of object or discovery priority.

| Gaia DR4 source ID | GALEX offset | Near UV | Far UV | Single | Two | Three | Best main sequence only |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2159582777032085760 | 0.34″ | 19.64 ± 0.09 | 19.81 ± 0.12 | 0.369 | 0.088 | 0.076 | 0.338 |
| 3960793689043290240 | 0.98″ | 20.03 ± 0.09 | 19.89 ± 0.18 | 0.224 | 0.066 | 0.079 | 0.223 |
| 2256157075188271616 | 0.61″ | 19.02 ± 0.08 | 18.69 ± 0.09 | 0.185 | 0.068 | 0.076 | 0.164 |

Ultraviolet magnitudes use the AB scale. The last four columns give root mean square error in units of the mean fitted optical flux. Lower is better. The final column takes the lowest test error among the one, two and three main sequence fits, giving that alternative the benefit of the three comparisons.

![Measured spectra and selected single and double templates. Shaded sections indicate withheld wavelengths.](figures/spectra.png)

**First follow-up choice** is 2159582777032085760. It has the smallest ultraviolet offset and the biggest reduction in error. Its three-template fit improves slightly again, so the number of components remains uncertain. For 3960793689043290240, the two-template model underpredicts the optical brightness by about one magnitude at the measured distance. For 2256157075188271616, Gaia flags possible variability. Observations at different epochs can change the apparent colours.

## How the sample was selected

We examined 1,130 optical outliers. Of 849 measurable comparisons, 481 repeated the direction and approximate size of the Gaia colour difference in another survey. We screened for previous identifications, specialist catalogue entries and astrometric quality, leaving 69 targets for ultraviolet follow-up. Only 13 neighbourhoods returned any nearby GALEX rows. Six targets had clean near-ultraviolet counterparts and three passed both bands. The 56 empty fields are inconclusive. These counts describe a selected search sample and cannot estimate a sky frequency.

For each published source, Pan-STARRS independently measured the target and the original comparison star. In both data sets g minus r is bluer and r minus i and i minus z are redder relative to the comparison star. The three-dimensional colour differences agree in direction with cosines above 0.97. The original comparison stars have different parallaxes. The [additional comparison sample](tables/comparison_stars.csv) uses nearby stars selected by Gaia colour, apparent magnitude and approximate absolute magnitude before reading Pan-STARRS colours. Only 1, 21 and 24 respectively had usable measurements. Other stars in the latter two fields can show comparable colour curvature. We make no rarity claim from these comparisons.

We moved Gaia positions to approximate survey epochs using proper motion. A single GALEX source within 4 arcsec was required. All three lie inside 1 arcsec at the assumed epoch of 2007.5. Both bands have zero artifact and extraction flags and uncertainties at most 0.2 mag. All have 2MASS J and H measurements within 1 arcsec of positions propagated to 2000. Blank K entries failed our quality cut. The Gaia DR3 and DR4 cones each contain only the target within 9 arcsec. This does not exclude a faint neighbour or an unresolved blend.

## The spectral test

We binned flux-calibrated Gaia DR4 BP/RP spectra at 20 nm intervals. Each wavelength column gives the mean flux density in W m⁻² nm⁻¹ over a 20 nm bin named for its centre. We used 45 white dwarf templates and 61 main sequence templates selected from Gaia stars. We combined one, two or three observed spectra with replacement, scaling each to ten parsecs using its parallax. The full grid has 209,933 combinations per target. We repeated the search without white dwarf templates.

For each order we minimized the mean squared difference in normalized flux over 14 training bins plus a luminosity penalty equal to the square of 0.05 times the magnitude mismatch. All shapes are divided by their own training mean. Nine bins spanning 500–560, 680–740 and 840–900 nm were withheld, with guard bins on either side. No UV or IR measurements entered the model fits. The selected pairs each combine a white dwarf template and a late main sequence star. The comparison is conditional on the library and the adopted distances. Fluxes in neighbouring bins are correlated, and the optical sample was preselected for unusual colours. There is no significance estimate from the test errors. We did not fit extinction, metallicity or a physical binary evolution model.

## Catalogue checks and next observation

On 12 December 2026 Perth time we checked SIMBAD within 20 arcsec, VSX, ASAS-SN, the ZTF periodic catalogue and the Multiple Star Catalogue within 5 arcsec, and Zenodo by identifier. We also checked Gaia DR4 two-body tables and two specialist catalogues by identifier and within 5 arcsec. No match in these searches established an earlier classification. See [query outcomes](tables/prior_checks.csv) and [specialist matches](tables/catalogue_checks.csv). The databases have selection limits and incomplete coverage. A wider literature search could find previous recognition.

Obtain a spectrum covering the blue hydrogen lines and red molecular bands in the same exposure. Look for both components and check their spatial alignment. Repeated radial velocities could then test orbital motion.

## Reproduce the result

Run `python verify_as050.py` with Python 3.10 or later. This checks file hashes, the two-survey contrasts and the reported withheld errors, then queries Gaia, Pan-STARRS, GALEX and 2MASS. Unavailable services return a nonzero exit code. Use `python verify_as050.py --offline` to check the files and calculations only. Run `python refit.py` with NumPy to search the full and restricted grids from the included spectra and reproduce the 18 winning fits. The verifier does not repeat the initial outlier search or every prior identification query.

## Sources and credit

- [ESA Gaia archive](https://gea.esac.esa.int/archive/) and the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac) for astrometry, photometry and spectra. Gaia is an ESA mission. National institutions, particularly those in the Gaia Multilateral Agreement, fund DPAC.
- [GALEX revised source catalogue](https://cdsarc.cds.unistra.fr/viz-bin/cat/II/335), [2MASS point source catalogue](https://cdsarc.cds.unistra.fr/viz-bin/cat/II/246), [Pan-STARRS DR2 at MAST](https://catalogs.mast.stsci.edu/panstarrs/), [SIMBAD](https://simbad.cds.unistra.fr/) and [VizieR](https://vizier.cds.unistra.fr/).
- [Li et al. candidate catalogue](https://doi.org/10.5281/zenodo.14569070) and [Rebassa-Mansergas et al. catalogue](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/699/A153). The comparison tables retain original Gaia identifiers. Read them as strings or 64-bit integers.

Sean Russell · Space Dealer · Slop Dealer Research Institute, Perth, Western Australia. The MIT licence covers original code. Survey data retain their source terms.
