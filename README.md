# PC-13055 · A LISA model-comparison forecast

Jing-Hong Han · College of Science, China Agricultural University

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13055) · [Methods, numerical region and references](Proof.md) · [Results at the threshold](tables/region.csv) · [Research log](log.md)

With a Bayes-factor threshold of 100, 103 of 240 specified mean-data injections favor a phase-transition model over instrumental noise and astrophysical foregrounds. Only 21 also beat every reference competitor, and seven pass an expanded comparison. Six survive all five forecast settings. These are design points. They carry no probability weights over physical scenarios.

One exact obstruction explains why detection is easier than attribution. The collision shape is shared with one of 17 components of the chosen inflationary broken-power-law search. With shared scale and location priors, the collision-only Bayes factor against that bank is at most 17 regardless of data quality.

## Reproduce

The reference environment used Windows, Python 3.13.7, NumPy 2.3.3 and SciPy 1.16.2. Run the following commands from this directory. No online data are required. The first stress run creates the fixed design bank used in later comparisons.

```sh
python -m pip install -r requirements.txt
python lisa.py base
python lisa.py fine
python lisa.py three_year
python lisa.py wide
python lisa.py geometry
python stress.py base
python stress.py fine
python stress.py three_year
python stress.py wide
python stress.py geometry
python check.py
python refine.py
```

- [Fine-grid reference](tables/fine.csv) contains the 240 parameter points, marginalized log evidence ratios against each bank, the worst comparison and its label.
- [Expanded comparison](tables/stress_fine.csv) uses zero-based row IDs. It includes the extra broken power laws, small-loop string bank and the weakest log ratio after retaining the original comparisons.
- [Design bank](tables/design.csv) gives the targeted slopes and sharpness. Its log location was used only in finding the shapes. The evidence re-integrates location and amplitude.
- [Quadrature comparison](tables/quadrature.csv) and [test output](validation.txt) report numerical controls. Last digits of the optimized shape parameters can depend on the numerical environment.

## Scope and verification

This is a conditional grid forecast in a local Gaussian band-power model with linearized nuisance uncertainties and a deterministic sky integral. The official problem has expert review. The full space of phase transitions, alternative templates, priors and noise realizations remains open. The forecast is separate from an end-to-end SGWBinner analysis.

[Evidence.lean](Evidence.lean) formalizes five algebraic lemmas. Run `lake env lean /path/to/Evidence.lean` in a matching Mathlib project on Lean 4.35.0. [Axiom output](lean_output.txt). The sky integral, numerical evidence and astrophysical assumptions are documented separately.

OpenAI Codex assisted in literature review, derivation, coding, checking and writing. [Timestamped, redacted tool excerpts](trace/events.jsonl). Code under [Apache-2.0](LICENSES/Apache-2.0.txt), text and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
