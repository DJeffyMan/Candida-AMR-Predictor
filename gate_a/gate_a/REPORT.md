# Gate A — the generalization gate

**Question.** At residue positions the model has never seen, can a model built from
several features beat the single best feature on its own?

**Verdict: PASS, with a caveat.** The combined model reaches a held-out AUC of
**0.667** (95% CI 0.613–0.712), clearly above chance
(permutation p = 0.005). It beats the best single feature, GEMME conservation
(AUC 0.627), in every one of 20 fold assignments and in all six azoles.
But the margin is small: ΔAUC = **+0.038**, and the 95% confidence interval from
resampling positions is -0.006 to +0.080, which just touches zero.

## What was done

Data: the ERG11 deep mutational scan of Bédard et al. (Landry lab), file
`select_coef_all_conditions_CB_2023-12-07.csv`. Missense variants only, 3,819 of them
across 201 positions. **3,762** have all three features; 57 are missing FoldX values.

Label (fluconazole, the primary model): a variant is **resistant** if its selection
coefficient is positive and its Benjamini–Hochberg adjusted p is below 0.01. That gives
914 resistant variants, 24.3% of the set.

Features, three of them:

| Feature | Source file | What it is |
|---|---|---|
| GEMME conservation | `CaErg11_GEMME.txt` | How intolerant the alignment is of this substitution |
| FoldX ΔΔG | `foldx_CaERG11.csv` | Predicted change in protein stability, kcal/mol |
| Distance to heme | `summary_structure_dist_substrate3.xlsx` | Minimum distance in Å from the residue to the HEM group |

Splitting: all 198 positions are divided into 5 folds. The model trains on four folds and
predicts the fifth, then rotates. **No variant is ever predicted by a model that has seen
another variant at the same position.** `StratifiedGroupKFold` grouped on position, repeated
over 20 independent fold assignments.

Models compared: logistic regression on all three standardised features, against each
feature used alone as a score. For the single-feature baselines the *direction* of the
feature (does higher mean more resistant, or less?) is decided on the training folds only,
so the baselines get no peek at the test fold either.

## Results

![Gate A generalization](figures/gate_a_generalization.png)

**Figure 1.** (a) ROC curves on held-out positions. (b) Bootstrap distribution of the
combined model's advantage over GEMME alone, resampling the 198 positions 2,000 times.
(c) The observed held-out AUC against 200 runs in which the resistance labels were shuffled
between whole positions and the entire cross-validation was repeated. (d) The same
comparison for all six azoles. Flu = fluconazole, Itra = itraconazole, Vori = voriconazole,
Posa = posaconazole, Isa = isavuconazole, Clo = clotrimazole.

| Model | Held-out AUC | 95% CI | Average precision |
|---|---|---|---|
| Combined (3 features) | 0.667 | 0.613–0.712 | 0.351 |
| GEMME alone | 0.627 | 0.586–0.665 | 0.303 |
| Distance to heme alone | 0.583 | 0.520–0.645 | 0.288 |
| FoldX ΔΔG alone | 0.548 | 0.500–0.596 | 0.262 |
| Random guessing | 0.500 | — | 0.243 |

Three independent ways of asking whether the advantage is real:

- **Across fold assignments.** The combined model wins in 20 of 20, mean advantage +0.040.
- **Across folds.** It wins in 82 of 100 individual folds (Wilcoxon p = 1.7 × 10⁻¹³).
- **Resampling positions** — the strictest test, because position is the unit that has to
  generalize. ΔAUC = +0.038, 95% CI -0.006 to +0.080, one-sided p = 0.041.

The first two tests say the combined model is reliably better. The third says the
improvement is not large compared with the spread between positions. Both are true; the
third is the one to quote in a write-up.

**Fitted coefficients** (standardised units, model refit on all 3,762 variants):
GEMME +0.522, distance to heme -0.432, FoldX ΔΔG -0.080. Less conserved and
closer to the heme means more likely resistant, which is the direction the biology predicts.
FoldX contributes almost nothing once the other two are in.

### Calibration

![Calibration](figures/gate_a_calibration.png)

**Figure 2.** Held-out probabilities against the fraction that really are resistant, in ten
equal-sized bins. Error bars are Wilson 95% intervals. Brier score 0.174, against 0.184 for
a model that always predicts the base rate.

The probabilities are roughly honest in the middle of the range but the model never commits:
the highest probability it ever gives any variant is **0.63**. The top bin is also
over-confident (predicts 0.46, observes 0.35). So a calibrated tool built on
these three features can say "probably not resistant" with some confidence, but can never
say "probably resistant". That is a direct constraint on the deliverable, and the strongest
argument for adding ESM.

### All six azoles

| Azole   |    n |   n resistant |   % resistant |   Combined AUC |   GEMME AUC |   FoldX AUC |   Heme-distance AUC | Best single   |   ΔAUC |
|:--------|-----:|--------------:|--------------:|---------------:|------------:|------------:|--------------------:|:--------------|-------:|
| Fluco   | 3762 |           914 |          24.3 |          0.666 |       0.627 |       0.548 |               0.583 | gemme         |  0.039 |
| Itra    | 3762 |           980 |          26   |          0.649 |       0.629 |       0.555 |               0.561 | gemme         |  0.02  |
| Vorico  | 3762 |          1018 |          27.1 |          0.639 |       0.61  |       0.54  |               0.573 | gemme         |  0.029 |
| Posaco  | 3762 |           980 |          26   |          0.643 |       0.634 |       0.553 |               0.546 | gemme         |  0.009 |
| Isa     | 3762 |           992 |          26.4 |          0.64  |       0.617 |       0.537 |               0.559 | gemme         |  0.023 |
| Clotri  | 3762 |           861 |          22.9 |          0.641 |       0.636 |       0.563 |               0.54  | gemme         |  0.005 |

The combined model is ahead for all six. The margin is largest for fluconazole (+0.039) and
smallest for clotrimazole (+0.005).

## Loose end from Check 5, now closed

The project notes said the GEMME file was "a bare matrix with no row labels" and that
alphabetical A→Y row order had been assumed. That is not quite right: **`CaErg11_GEMME.txt`
does carry row labels** — the first column of each data row is the one-letter amino-acid
code in lower case (`a c d e f g h i k l m n p q r s t v w y`). Only the derived
`CaErg11_GEMME.csv` loses them, because the authors' own conversion script writes them into
a column headed `V1`.

The column-to-position mapping was then checked against biology, not assumed. GEMME leaves
the wild-type cell of each column empty. With the mapping `V_n → position n`, the GEMME value
at the wild-type residue is empty at **201 of 201** scanned positions. Shift the mapping by
one in either direction and that drops to 15 of 201. The mapping is correct, and the
alphabetical row order the project assumed was right.

## What this does and does not establish

It establishes that there is real, position-transferable signal in these three features,
and that combining them is better than the best one alone.

It does not establish that the signal is strong. An AUC of 0.66 is modest. At the base rate
of 24%, among the 10% of variants the model ranks highest, 35% are actually
resistant — better than 24%, but not a diagnosis.

Caveats worth stating plainly:

1. One organism, one gene. This is *C. albicans* ERG11. Nothing here shows it transfers to
   *C. auris*.
2. The label is a laboratory selection coefficient, not a clinical MIC.
3. Positions are not fully independent — residues near each other in the structure share a
   distance-to-heme value — so even position-held-out splitting is slightly optimistic.
4. Three features only. ESM was not used, as the gate specified.

## Reproducing this

```
bash code/download_inputs.sh      # fetches the four source files from the Landry lab repo
python code/gate_a.py             # rebuilds every table and both figures
```

Source: Bédard C. et al., *Most azole antifungal resistance mutations in the drug target
provide cross-resistance and carry no intrinsic fitness cost*, repository
<https://github.com/Landrylab/Bedard_et_al_2023>.
