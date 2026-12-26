# Gate A — can the model predict at residue positions it has never seen?

This folder holds everything for Gate A of the *Candida* azole-resistance project:
the data, the code, the figures and the write-up.

---

## The one-line answer

**Yes — but only just.** A model that combines three features reaches an AUC of **0.67**
at held-out positions, against **0.63** for the best single feature (GEMME conservation)
and 0.50 for guessing. The gate passes. The margin over the single feature is small
(+0.038), so the honest claim is "the combination helps a little", not "the combination
is much better".

Read `REPORT.md` for the full result, the three significance tests and the caveats.

---

## What the test actually does

The worry behind this gate is simple. There are only 201 residue positions in the scan,
and about 19 variants at each one. If you split the 3,819 variants at random, variants
from the *same* position land in both the training set and the test set. The model can
then learn "position 450 is a resistance hotspot" and look clever on the test set without
being able to say anything about a position it has never seen. A clinical tool has to
handle new positions, so that kind of score would be a lie.

So instead the **positions** are split, not the variants. The 198 usable positions are
dealt into 5 folds. The model trains on four folds and predicts the fifth, then rotates,
until every variant has been scored by a model that never saw *any* variant at its
position.

Then the combined model is compared with each feature used on its own. That is the real
bar: if one feature alone does just as well, there is no point building a model.

---

## What is in this folder

```
gate_a/
├── README.md                          <- you are here
├── REPORT.md                          <- the full write-up, with both figures
├── figures/
│   ├── gate_a_generalization.png      <- Figure 1: the main result, four panels
│   └── gate_a_calibration.png         <- Figure 2: are the probabilities honest?
├── tables/
│   ├── erg11_features_joined.csv      <- every fluconazole variant with its 3 features
│   ├── gate_a_summary.csv             <- the headline numbers
│   ├── gate_a_fold_results.csv        <- all 100 folds (20 assignments x 5 folds)
│   ├── gate_a_by_drug.csv             <- the same test for all six azoles
│   ├── gate_a_heldout_predictions.csv <- the held-out probability for every variant
│   └── gate_a_calibration.csv         <- the ten calibration bins
├── inputs/                            <- the four source files, already downloaded
└── code/
    ├── download_inputs.sh             <- re-fetches the source files from the Landry lab repo
    └── gate_a.py                      <- rebuilds every table and both figures
```

---

## Running it yourself

You need Python with `numpy`, `pandas`, `scipy`, `scikit-learn`, `matplotlib` and
`openpyxl`.

```bash
cd gate_a
python code/gate_a.py            # about 1 minute; inputs/ is already here
```

If you ever need the source files again, `bash code/download_inputs.sh` re-fetches them
(a ~270 MB download, from which it keeps only the four files).

It prints the headline numbers as it goes and rewrites everything in `tables/` and
`figures/`. The random seeds are fixed, so you should get the same numbers.

The four source files come from the Bédard et al. repository,
<https://github.com/Landrylab/Bedard_et_al_2023>:

| File | What it gives |
|---|---|
| `select_coef_all_conditions_CB_2023-12-07.csv` | the deep mutational scan: selection coefficient and p-value for every variant in every azole |
| `CaErg11_GEMME.txt` | GEMME conservation score for every possible substitution |
| `foldx_CaERG11.csv` | FoldX predicted stability change, ΔΔG |
| `summary_structure_dist_substrate3.xlsx` | distance from every residue to the heme, the drug and lanosterol |

---

## Things worth knowing before you build on this

1. **The GEMME row-order question is settled.** The project notes said the GEMME matrix
   had no row labels and that A→Y order had been assumed. The `.txt` file *does* have row
   labels; only the `.csv` the authors derived from it loses them. The mapping was then
   checked against biology — GEMME leaves the wild-type cell empty, and with the obvious
   mapping that lines up at 201 of 201 scanned positions, versus 15 of 201 if you shift it
   by one. See the "Loose end from Check 5" section of `REPORT.md`.

2. **FoldX ΔΔG barely contributes.** On its own it is AUC 0.55, and in the combined model
   its coefficient is −0.08 against +0.52 for GEMME and −0.43 for distance to heme. Almost
   all of the signal is conservation plus how close the residue sits to the heme.

3. **The model never says "probably resistant".** The highest probability it gives any
   variant is 0.63, and it is over-confident even there. For a tool whose selling point is
   calibrated probabilities, that is the finding that matters most. It is the strongest
   argument for adding the protein-language-model feature (ESM), which this gate
   deliberately left out.

4. **This is *C. albicans*, not *C. auris*.** Gate A says the three features carry
   position-transferable signal in the organism they were measured in. Whether that
   survives the jump to *C. auris* is a separate question, and Checks 2, 3 and 4.
