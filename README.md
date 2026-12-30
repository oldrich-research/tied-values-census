# How often do two measurements that physics ties together disagree?

In our census, about as often as two measurements of the same thing. We set 14 kinds of such cross-checks against 6 kinds of repeated measurements and see no clear difference.

**How often do two published values that physics ties together disagree? A census of 42 relations**
Oldřich Dvořák, 2026-12-30. Preprint, not peer-reviewed. DOI [10.5281/zenodo.25759507](https://doi.org/10.5281/zenodo.25759507)

The same in plain words, with the numbers and their limits: [English](https://research.oldrich.me/measurements/tied-values/) · [Czech](https://research.oldrich.me/cs/mereni/svazane-hodnoty/)

## In plain words

The density of a mineral can be found by weighing a piece and measuring its volume, or from the size of its crystal cell and the mass of its atoms. For a perfect crystal both roads lead to the same number. Physics ties many published values together like this. Do such pairs disagree more often than two measurements of one and the same quantity?

We see no clear difference. From open tables we formed 103,990 comparisons in 37 relations, from atomic nuclei to glaciers and stars; five more relations of the census cannot be compared in this way. In 20 of the 37 the tables let us estimate the error of the difference, sometimes from the error of one value only. In each we worked out what share of the pairs differs by more than twice that error and then took the mean, every relation with the same weight: 17.2 per cent for quantities tied by physics, 16.2 per cent for repeated measurements. If the differences followed the normal law with these errors, it would be 4.6 per cent. On average, large differences are thus more common than that law would give, in both kinds. Why, these numbers alone do not say.

Whoever finds two tied values more than three errors apart can now see how common that was in our tables. With the same weight for each of the 14 cross-checks it happened in about one comparison in twelve, with all comparisons of these 14 thrown together in about one in twenty-five. This is no forecast for a new measurement. The paper also proposes two observing tests; they test individual stars, not these shares. One of them: on 17 January 2027 near 14 h UT the brighter star of the pair HD 30339 should, by our orbit, be moving away from the Solar System at about 35 km/s; by the orbit values published in 2002 it never goes above about 20.5.

## The numbers

A cross-check compares two different quantities that a law ties together; a repeat compares two values of one quantity. Each relation has equal weight. “Error” means here the error of the difference, which we built from the published uncertainties.

| | |
|---|---|
| More than two errors apart: 14 cross-checks · 6 repeats | 17.2 % · 16.2 % |
| Difference, with a rough 95 % interval from drawing the relations anew | +1.0 percentage points (−5.9 to +8.5) |
| More than three errors apart | 8.3 % · 9.0 % |
| More than five errors apart | 3.3 % · 2.9 % |
| Own forecasts written down before the test, not all of them blind; we sorted the outcomes ourselves | 15 of 28 met, partial results included; nine missed, four set aside or not scorable |
| HD 30339, speed of the brighter star along the line of sight on 17 January 2027, 14 h UT (± 2 h) | 35.1 ± 0.2 km/s; the 2002 orbit peaks at about 20.5 km/s. A speed below 30 km/s in these hours would refute our orbit, if it is measured against the centre of mass of the solar system, with a known zero point and to 1 km/s |

± is one standard error unless said otherwise.

![Share of comparisons that differ by more than a given number of errors. The curves for cross-checks and repeats run close together up to about five errors; beyond that the repeats fall lower. Beyond two errors they stand at 17.2 and 16.2 per cent, where the normal law gives 4.6.](figure.png)

Share of comparisons that differ by more than z errors. Thick blue: mean of the 14 cross-checks; thin blue: each of them alone. Dashed orange: mean of the 6 repeats. Squares and triangles: repeated nuclear and particle measurements from an earlier survey (D. C. Bailey, 2017). Grey: mean of 13 further relations with our own fits. Dotted: the normal law. Right: how many errors cover 68 and 95 per cent of the differences in each relation.

## What this does not show

- It is no proof that both kinds disagree equally often. If the relations were independent draws, an excess of 12 percentage points would have been found with a probability of 80 per cent, one of 9 points only with even odds.
- The relations are those we could find in open tables, not a random sample. One more cross-check, the tilt of eclipsing star pairs, we calculated and left out; with it the difference would be about +1.4 or +2.5 points, depending on which stars count.
- We made this comparison our main question, and gave each relation equal weight, only after a first count had shown nearly equal shares, 16.5 and 16.4 per cent. We chose the limit of two errors knowing the results at two, three and five. The interval does not account for these choices. Which relation is a cross-check and which a repeat we also settled only after a first run, and the line is not sharp. Changing how we weight the data or which relations we include gives differences from −5.2 to +9.3 percentage points. At +9.3 only six cross-checks and two repeats remain.
- After a first look at the data we narrowed the samples of stars in three cross-checks, and in one of them we also corrected the parallaxes that give the distances. With the samples as first written down, without that correction and with the errors as we calculate them now, the difference beyond two errors would be +6.4 percentage points (rough interval −2.0 to +15.9) instead of +1.0, and differences beyond one error would be clearly more frequent among the cross-checks. Beyond two errors the original samples with corrected parallaxes give +5.3 points. Leaving out every relation between stars gives +1.8, again beyond two errors.
- Beyond ten errors the cross-checks lie higher, 1.5 against 0.6 per cent, and the rough interval of the difference just excludes zero. Leave out one of several single relations and it takes in zero, so we do not count this as an excess.
- In a separate group of 13 relations for liquids and crystals the mean share beyond two errors is 43 per cent, but there our own fits add to the error. Four more relations, whose errors we partly estimated ourselves, enter no mean.
- In four relations we used the notes of the nuclear data base ENSDF to leave out copied and derived values. We then checked random rows against its records: of 300 rows kept, 7 held such a value and 4 were unclear; of 160 rows left out, 13 should have stayed and one was unclear. Suppose that no pair wrongly kept differs by more than two errors, as in our sample, and that each share of mistakes lies between zero and the upper end of its own 95 per cent interval. Then the difference between the two kinds beyond two errors lies between −0.59 and +1.42 percentage points.
- Several hundred large discrepancies were not looked into one by one. None that we followed met all three conditions: surviving the check of its sources, independent confirmation, and a repeat in related objects.

## Recompute the numbers

```sh
cd supplement
pip install -r requirements.txt
sh run_all.sh python3
```

We left out rows that may not be passed on, or where permission is unclear; for them the programs use our stored statistics and name the affected results. Of the 28 forecasts they recompute six. The README of the supplement gives the limits.

## Files

| path | content |
|---|---|
| `paper.pdf` | the paper, 12 pages, in English |
| `figure.png` | Fig. 1 of the paper |
| `supplement/` | Prepared inputs, programs, reference results; its README says what each file is |
| `source/` | LaTeX source |
| `CITATION.cff` | machine-readable citation of the paper and its data |
| `LICENSE`, `LICENSE-GAIA.txt` | licences, see below |

The archived version is the Zenodo record; the files of the [release](https://github.com/oldrich-research/tied-values-census/releases/tag/v1) are the same byte for byte.

## How to cite

```bibtex
@misc{dvorak2026tiedvaluescensus,
  author    = {Dvořák, Oldřich},
  title     = {How often do two published values that physics ties together disagree? A census of 42 relations},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25759507},
  url       = {https://doi.org/10.5281/zenodo.25759507}
}
```

## Licence

Paper, programs and results: [CC BY 4.0](LICENSE). Inside the supplement another licence holds for `supplement/input/gaia/`: contains data of ESA's mission Gaia, processed by the DPAC, distributed under [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/); credit: ESA, Gaia DPAC. Not for commercial use without ESA's permission. See [LICENSE-GAIA.txt](LICENSE-GAIA.txt). Data of other owners stay under their own terms (README of the supplement).

## Use of AI, contact

Large language models were used in collecting and comparing the tables, in the computations, in the independent reanalysis and in drafting the text; the author directed the work and takes full responsibility for its content (statement in the paper). Corrections and questions: research@oldrich.me
