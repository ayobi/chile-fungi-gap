# Checks added after the result was known

None of these was part of the locked protocol, and none decides the answer of the study. They look at how much it depends on the
names in the list and on the version of the identification method. All use the repaired result in `second_look_fix`.

| Script | What it does | Results |
|---|---|---|
| `cristian_checks.py` | looks for ITS sequences of gap species under other names and in linked GenBank records | `names_review/not_gap.tsv` |
| `names_review.py` | repeats the test with the names as C. Riquelme judged them (`names_reviewed.tsv`) | `names_review/` |
| `itsure_chile.py` | repeats the test with genera from ITSure 0.4.0, and compares its species names with the list | `itsure_chile/` |
| `new_records.py` | looks up in GBIF the species that ITSure named and mycoBaseCL does not have | `new_records/` |
| `soil_names.py` | picks those species and counts the answers for the manuscript | `soil_names/` |

The names in `new_records` are leads for the catalogue, not records. They rest on ITS2 alone. GBIF was asked on 26 December 2026.

The checks also use a preliminary version 1.1 of mycoBaseCL (C. Riquelme, unpublished). That file, and
`names_on_the_list.txt`, which is made from it, are not here, and two
species that only v1.1 has are left out of `not_gap.tsv` and `taken_off.tsv`. `names_review.py`, `soil_names.py` and
`new_records.py` need the full files to run again.
