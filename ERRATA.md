# Implementation clarifications and corrections

These notes provide clarification and minor corrections to the [2025 *Journal of Proteome Research* paper](https://doi.org/10.1021/acs.jproteome.4c00742).

## Methodological clarifications

### SVM class weights

The manuscript states that the SVM class weights C+ and C− are selected from
{0.1, 1, 10}. The implementation also requires C− ≥ C+, leaving six candidate
combinations. This implementation is intentional and is similar to how the Percolator software chooses its class weights.

### Random tie-breaking

The implementation of Algorithm S3a in the supplementary material breaks ties
uniformly at random among the highest-scoring peptide-spectrum matches (PSMs).
Each distinct tied peptide's chance of winning is therefore proportional to
its number of tied PSMs. The winning PSM also supplies the peptide's features.

## Software correction

### Cross-validation fallback in `train_cv()`

When cross-validation still finds no discoveries after the retry with `BC1=0`,
`train_cv()` increases `alpha` in steps of 0.005. Previously, the loop rebuilt
the scorer without passing `p` and `mult`. The scorer reverted to its defaults
(`p = 0.5`, `mult = 1`), giving a training value of `c = 3/4`. With two decoys
(`mult = 2`) and `p = 0.5`, the intended value is `c = 2/3`.

The scorer now uses the supplied `p` and `mult` at every step.
