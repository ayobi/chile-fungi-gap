# Which of Chile's fungi still lack a reference sequence?

Protocol, scripts and tables for a comparison of the Chilean fungal catalogue mycoBaseCL with public
reference sequences, and for a pre-specified test on Chilean forest soil.

- `PROTOCOL.md` was fixed before any survey read was opened. `protocol_hashes.txt` lists the SHA-256 of every
  file it depends on. `main_test.py` refuses to run if any of them has changed.
- Species names come from mycoBaseCL v1.0 (Riquelme 2026, doi:10.5281/zenodo.19702115).
- `samples.tsv` lists the soil samples used.
