# Changes after the protocol was locked

`PROTOCOL.md` v1.0 was locked on 24 December 2026 (tag `protocol-v1.0`, doi:10.5281/zenodo.25611818). That file and the
scripts and tables listed in `protocol_hashes.txt` have not been changed since.

## 25 December 2026: the second look

**What was wrong.** A target must not match any named sequence at 98.5% or more (section 5.4, rule 3). VSEARCH counts the
letter N as a match to any base. A few named records hold long runs of N, so they matched clusters they have nothing to do
with. One of them, MH221042 (*Lilapila jurana*, 708 N in a row), matched 496 clusters. Such clusters were wrongly left out of
the targets. The fault was found after the result was known, while looking up two sequences by hand.

**The repair.** `second_look_fix/second_look_fix.py` cuts runs of 10 or more unclear letters out of the reference records. It
keeps pieces of at least 100 letters with no more than 5% unclear ones. It then runs the locked `main_test.py` and
`rehearsal_v3.py` again, unchanged, and repeats only the second look. No rule, cutoff, group or seed was changed.

**Both results**, for Agaricomycetes:

| | Targets | On the list | Genera | Gap share | By chance | p | Answer |
|---|---|---|---|---|---|---|---|
| As locked (`main_test/RESULT.txt`) | 611 | 539 | 60 | 25.3% | 24.2% | 0.3443 | no |
| Repaired (`second_look_fix/main_test/RESULT.txt`) | 731 | 611 | 65 | 25.2% | 23.8% | 0.3198 | no |

**The trial in section 6** used the same kind of search. For the chosen definition, false alarms go from 7.2% to 7.6% (limit
10%), the right genus from 35.1% to 35.9% and the wrong genus from 1.4% to 1.5%. The rule picks the same definition as before.

## Checks added after the result was known

These explain the answer and do not decide it. Both use the repaired result.

- `second_look_fix/distance_check_fix.py`: the test without targets that are far from every named species.
- `second_look_fix/strength_after_run_fix.py`: how often the test would have said yes, given the targets we got.

26 December 2026, in `later_checks`:

- `names_review.py`: the test with the names as C. Riquelme judged them, for v1.0 and the preliminary v1.1 of the catalogue. The
  answer stays no (p between 0.40 and 0.50).
- `itsure_chile.py`: the test with genera from ITSure 0.4.0, a later version of the identification method. The answer stays no
  (p 0.36 at an error rate of 20%, 0.41 at 10%).
- `new_records.py` and `soil_names.py`: species that ITSure named in the soil data and the catalogue does not have. This is not
  about the question of the study.
