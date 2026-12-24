# Do Chile's unnamed soil fungi already have names? Protocol

**Version 1.0, 23 December 2026.** Fixed by the git tag `protocol-v1.0` and the checksums in `protocol_hashes.txt`. Up to
this point no read from D1 or D2 has been downloaded, searched or classified. Of D3, 300 read pairs were opened to see
which region they cover, and D3 was then dropped. The only results seen so far are the name counts in section 2, the
trials and hand check in section 6, and the lists of samples. How the drafts changed is in section 13.

## 1. Question

Soil surveys in Chile return many fungal sequences that match no named species. Some may come from species
that already have a name and are on the Chilean list, but have never been sequenced.

**Main question.** Do unnamed sequences fall in the genera where Chile has unsequenced species, more than
chance and genus size would predict?

This is a question about genera. It cannot say that a given sequence is a given species. Only sequencing a
specimen can do that.

## 2. What is already known

Names in mycoBaseCL v1.0 (Riquelme 2026, doi:10.5281/zenodo.19702115) were compared with the names in UNITE
v10.2 (full UNITE+INSD, Fungi, 20.11.2026) and EUKARYOME v2.1 (ITS), using NCBI Taxonomy for synonyms
(`mycobase_gap_v3.py`; input SHA-256 values in `gap_results/summary.txt`).

| Species compared: 6,032 | Count | Share |
|---|---|---|
| Have a reference (name, synonym or linked accession) | 2,843 | 47.1% |
| Similar name only, to be checked | 530 | 8.8% |
| Nothing found | 2,659 | 44.1% |
| Nothing found, but the genus is in a reference | 2,267 | 37.6% |

A **gap species** is one of these 2,267: on the Chilean list, not in either reference, genus present. In
Agaricomycetes there are 461.

## 3. Data

| | Accession | Source | What it is | Use |
|---|---|---|---|---|
| D1 | PRJEB19308 | Marín et al. 2023, doi:10.1007/s42729-022-01078-2 | ITS2, MiSeq 2 x 300, 37 samples from 13 plots, soil of temperate rainforest, Andes and Coast | Main |
| D2 | PRJNA782644 | Almonacid-Muñoz et al. 2022, doi:10.3390/f13050756 | ITS2, Illumina 2 x 250, 12 fungal libraries, soil and rhizosphere of *Nothofagus obliqua* forest and pine plantation | Main, the 6 native-forest samples only |
| D3 | PRJNA970541 | Schön et al. 2023, doi:10.1371/journal.pone.0290398 | Root tips and soil, *N. dombeyi* and *N. obliqua*, 8 stands | Dropped, the reads are ITS1 |

- **D1, from the paper.** Primers gITS7 and fITS7 (forward) with ITS4 (reverse). There are 13 plots of 30 x 30 m, each
  over 85% dominated by one mycorrhizal type: five ectomycorrhizal (*Nothofagus*) and eight arbuscular. Soil from each
  plot was pooled and three subsamples were taken from the pool, so the 37 samples are not independent. This does not
  affect the main test, which pools all samples. Plots A3.EM and A4.AM have two samples because one was removed from each.
- **D1, which sample is which plot.** The file names carry sample numbers. Sorted, they form 13 groups of three, except
  the third (16, 18) and fourth (25, 26), which have two. A3.EM and A4.AM are the third and fourth plots in the paper's
  table, so the numbers most likely follow that table. No test in this protocol uses it.
- **D2, from the paper.** Primers ITS3_2024F and ITS4_2409R. The project holds bacterial and fungal libraries. Sample codes
  RSN and BSN are rhizosphere and bulk soil from native forest, three each. RSP and BSP are from the pine plantation and are
  not used. If the names do not say which libraries are fungal, the first 1,000 read pairs of each native-forest library
  decide it: it is fungal if at least half carry the conserved ends of ITS2. There must be exactly 6.
- The runs used are listed in `samples.tsv`.
- **D3 was checked and dropped.** The paper says ITS2, but the sequencing primers it names (ITS1FI2 and ITS2) normally
  amplify ITS1. The rule, set before looking: `ena_checks.py` reads 1,000 pairs, 100 from each of 10 runs, to see which region
  they cover, and nothing else. D3 is kept if ITSxRust cuts ITS2 out of at least half of the pairs, and dropped if at least
  half are ITS1. **Result, 23 December 2026: dropped.** Only three
  of the ten runs could be reached, so 300 pairs were read, not 1,000. Of these, 295 (98%) were ITS1, none could be cut to ITS2,
  and the primers named in the paper amplify ITS1.
- **Not used:** PRJNA799353 (no paper or region confirmed) and the lenga dieback pilot (unpublished, and shared
  with others). Neither may be added after locking.

## 4. Scope

- **Main test: Agaricomycetes.** It has the most gap species of the groups expected in forest soil.
- **Second test:** Dothideo-, Sordario-, Eurotio-, Leotio-, Pezizo-, Glomero- and Tremellomycetes, keeping only
  genera whose primary lifestyle in FungalTraits (Põlme et al. 2020) is mycorrhizal or a soil, litter, wood or
  unspecified saprotroph (`in_second_test` in `genus_groups.tsv`).
- **Left out:** lichen-forming groups, rusts and smuts, and Laboulbeniomycetes. They count in section 2 only.

## 5. Method

**5.1 Reads to clusters** (`main_test.py`, `dada2_main.R`). Each dataset is handled on its own up to step 4.

1. *Primers.* Removed with cutadapt (error rate 0.1, overlap 15), then the far primer where a read runs through a short ITS2.
   Libraries can hold both read directions, so pairs are sorted by direction and each direction is kept apart until step 4. A
   direction with less than 1% of the pairs is ignored. If primers are found in fewer than 5% of pairs, they were removed
   before the reads were deposited, and the reads are used as they are. Between 5% and 50% the run stops.
2. *DADA2* with the settings of `its-novelty` (`code/dada2_its2.R`): no fixed length, maxEE 2 and 2, truncQ 2, no N, at least 50
   bases, chimeras by consensus. If fewer than 25% of the pairs pass the quality filter, forward reads are cut to 220 bases and
   reverse reads to 180, the lengths used by the authors of D1, and the filter is run again.
3. *ITS2* is cut out with ITSxRust. ASVs without a detected ITS2 are dropped.
4. *Pooling.* Identical ITS2 sequences are merged across directions and datasets. Those with fewer than 10 reads in total are
   dropped.
5. *Clusters.* The rest are clustered at 98.5% identity (vsearch, most abundant first). The most abundant sequence represents
   its cluster. A cluster stands in for a species.

ITSxRust needs some 5.8S and LSU at the ends of a read. This was tried on 715 real amplicons from another study, cut to
where the D1 primers sit. With both primers removed, ITSxRust still found ITS2 in 692 of them (97%).

**5.2 Reference.** UNITE general FASTA release for Fungi, v10.2 (doi:10.15156/BIO/3671841), the same release as
the gap count, cut to ITS2 with ITSx.

> **Names in the full dataset.** In the v10.2 *full* dataset, 99.7% of sequences with a species name are written
> `Genus_epithet_sp`, and `prep_split.py` would treat them as placeholders. The final `_sp` is removed when a full
> species name comes before it. The v10.2 *general* release, used as the reference, does not have this ending.

**5.3 Decisions.** The three-outcome identification of O'Brien, Marín and Parada (IMA Fungus, accepted;
`its-novelty` v0.3.1), unchanged, is used at genus rank, calibrated on the `lso` split, with an error budget of 0.20.
The calibration set is halved at random 20 times, and a call counts when at least half of the 20 agree.
At species rank a fixed cutoff of 98.5% is used instead. Both were chosen in section 6.

**5.4 Target clusters.** A cluster is a target when all three hold:

1. no named species in the reference is at least 98.5% identical to it;
2. at genus rank it is *identified*, with an error budget of 0.20;
3. no fungal sequence with a species name in full UNITE+INSD v10.2 or EUKARYOME v2.1 is at least 98.5% identical to it.

A cluster that is *absent* at genus rank is not a target. Its genus is unknown, so it cannot be compared with
the list. These clusters are counted and reported apart. So are targets in genera that are not on the Chilean list.

**5.5 Genus names.** The list follows Index Fungorum and the references do not always agree with it. A table,
`genus_map_final.tsv`, made before any survey read was opened, joins genera that are split in one source and not in the other
(*Cortinarius* and the genera recently separated from it are the main case). All counts use the joined genera.

## 6. Dress rehearsal, before locking

This uses reference sequences only, never survey reads. R1 and R2 are run by `rehearsal_v3.py`.

The test sequences are up to three per species from the full UNITE+INSD dataset, for Chilean Agaricomycetes species
that have a reference, never using a sequence that is also in the general release. Species being tested are taken out
of the calibration sets. Shares are averaged over species.

- **R1. False alarms.** The species is in the reference. How often is it wrongly called missing?
- **R2. Sensitivity.** The species is taken out of the reference. How often does the sequence become a target with
  the right genus, and how often with a wrong one? In the IMA Fungus benchmark, 22% of sequences whose species was
  missing were identified to genus at a budget of 0.10, so expect a low figure.

**Choosing the definition.** The first plan was to require *absent* at species rank. This may be too strict: a missing species whose nearest
relative is 95% identical is often called unresolved, not absent. So three definitions of a missing species are
compared, each with error budgets of 0.05, 0.10 and 0.20 for the genus call:

| Definition | The species counts as missing when |
|---|---|
| absent | the three-outcome method says absent at species rank |
| below97 | no named species in the reference is 97% identical or closer |
| below98.5 | the same at 98.5% |

The rule, fixed before the first rehearsal was run and not changed since: among the nine combinations, keep those with
R1 at or below 10% and with wrong genera making up no more than one tenth of the targets in R2. Of these, take the one
with the highest share of targets with the right genus. If another is within 2 percentage points of it, prefer *absent*
at 0.10. The choice is then written into section 5.4 and does not change after locking.

**First rehearsal (`rehearsal.py`, 23 December 2026).** 1,774 sequences of 685 species. Percentages are for the right
genus in R2:

| Definition | R1 | R2, budget 0.05 | 0.10 | 0.20 |
|---|---|---|---|---|
| absent | 0.4 to 1.8% | 1.5% | 4.2% | 12.0% |
| below97 | 11.4% | 7.7% | 22.0% | 40.5% |
| below98.5 | 22.5% | 10.5% | 27.1% | 50.6% |

By the rule this gives *absent* at 0.20: about 780 clusters of missing species for every 100 targets.

**What was wrong with it.** It tested rules 1 and 2 of section 5.4 but left out rule 3, the second look in the full
dataset. Rule 3 exists to catch false alarms, so R1 was measured for a looser definition than the one in this protocol.
Joining genera (section 5.5) was also left out, although 64.7% of the R2 sequences failed because their genus was
unresolved.

**A failed run (`rehearsal_v2.py`, 23 December 2026).** This version added rule 3, but a file-name clash let ITSx
overwrite the test sequences, and only 539 of the 1,774 were scored. Its numbers are not used. The first rehearsal was
not affected.

**Run without the genus map (`rehearsal_v3.py`, 23 December 2026).** A check only. All 1,774 sequences were scored.

| Definition | R1, budget 0.05 / 0.10 / 0.20 | R2 right genus | R2 wrong genus | Missing clusters per 100 targets |
|---|---|---|---|---|
| absent | 0.1 / 0.3 / 1.0% | 1.4 / 3.8 / 10.0% | 0.2 / 0.2 / 0.5% | 6489 / 2518 / 957 |
| below97 | 4.9 / 4.9 / 4.9% | 5.5 / 15.6 / 26.6% | 0.3 / 0.6 / 1.4% | 1724 / 616 / 358 |
| below98.5 | 7.2 / 7.2 / 7.2% | 6.3 / 17.2 / 28.8% | 0.3 / 0.7 / 1.7% | 1517 / 558 / 329 |

Rule 3 brings the false alarms of *below97* and *below98.5* under the 10% limit. By the rule this run would give
*below98.5* at 0.20. The next best, *below97* at 0.20, is 2.2 points behind, just outside the 2-point margin.

R2 may be too low here. Rule 3 rejects a sequence when another name matches it closely, and for these well-sequenced
species that name is sometimes a mislabelled record or a synonym of the species itself. The first rehearsal, without rule
3, gives the upper limit.

**Run with an older copy of the genus map (`rehearsal_v3.py`, 23 December 2026).** A check only. The map used was the first
draft, with 18 genera. The final map had already been written, and its SHA-256 recorded in draft 0.7, before this run was
seen.

| Definition | R1, budget 0.05 / 0.10 / 0.20 | R2 right genus | R2 wrong genus | Missing clusters per 100 targets |
|---|---|---|---|---|
| absent | 0.1 / 0.3 / 1.0% | 1.4 / 4.0 / 10.2% | 0.2 / 0.2 / 0.5% | 6489 / 2396 / 936 |
| below97 | 4.9 / 4.9 / 4.9% | 6.3 / 16.6 / 30.9% | 0.3 / 0.6 / 1.2% | 1509 / 581 / 312 |
| below98.5 | 7.2 / 7.2 / 7.2% | 7.1 / 18.4 / 34.0% | 0.3 / 0.7 / 1.4% | 1338 / 525 / 282 |

By the rule this run would also give *below98.5* at 0.20, 3.1 points ahead of the next best.

Its list of confused genera brought up two new pairs. *Dermocybe* is part of *Cortinarius* and would meet the rule for
joining. *Amarrendia* was sunk into *Amanita* (Justo et al. 2010), so its confusion with *Cortinarius* (32 species) probably
comes from mislabelled records. By then a result with a map had been seen, so the map was **not** changed. Both are handled
in a secondary analysis instead (section 9, item 5).

**Second rehearsal, the deciding run (`rehearsal_v3.py --genus-map genus_map_final.tsv`).** Adds rule 3 and the joined genera to the first rehearsal, with the same 1,774
sequences. The rule and its limits stay as they were. In the second look a sequence never counts itself or a record from
the same submission. EUKARYOME is left out of it, because it can hold the same sequence under another ID. A run without
the genus map is reported as a check. **The run with the final genus map decides, whatever it shows.** All runs are
reported.

**Result of the deciding run (23 December 2026, 21 genera joined).**

| Definition | R1, budget 0.05 / 0.10 / 0.20 | R2 right genus | R2 wrong genus | Missing clusters per 100 targets |
|---|---|---|---|---|
| absent | 0.1 / 0.3 / 1.0% | 1.4 / 4.0 / 10.3% | 0.2 / 0.2 / 0.5% | 6489 / 2396 / 922 |
| below97 | 4.9 / 4.9 / 4.9% | 6.4 / 17.3 / 32.0% | 0.3 / 0.6 / 1.2% | 1496 / 559 / 302 |
| **below98.5** | 7.2 / 7.2 / **7.2%** | 7.2 / 19.0 / **35.1%** | 0.3 / 0.7 / **1.4%** | 1328 / 507 / **274** |

**Chosen: *below98.5* with a genus budget of 0.20.** R1 is 7.2%, under the limit of 10%. Wrong genera are 3.8% of the targets,
under the limit of one tenth. The next best, *below97* at 0.20, is 3.1 points behind, outside the 2-point margin. K1 does not
apply. The definition is now in sections 5.3 and 5.4 and does not change.

**Joining genera (`genus_map_final.tsv`).** Two genera are joined only if a published source shows that (a) one has been sunk
into the other, or most of its species have, or (b) one was split from the other in 2020 or later, so that records still
carry both names. The confusion list of the rehearsal only suggests which pairs to look up. A pair may not be added or
removed because of its effect on R2. The map joins 21 genera into 9 (SHA-256
9a26dd6015f13cb1...). The last three (*Cyclomyces*, *Descomyces*, *Timgrovea*) were added after the run without the map, whose
list of confused genera showed them. The effect of the map on R2 had not been seen.

Pairs from the list that do not meet the rule stay apart, among them *Agaricus* / *Pholiota*, *Hydnangium* / *Laccaria*,
*Alnicola* / *Hebeloma*, *Deconica* / *Psilocybe*, *Foraminispora* / *Ganoderma* and *Stereum* / *Xylobolus*. Four are closer calls:

| Pair | Why it stays apart |
|---|---|
| *Setchelliogaster* / *Descolea* | Kuhar et al. 2017 moved some species, but Species Fungorum still accepts the genus. One of its two Chilean species, *S. tetrasporus*, seems to be closer to *Cortinarius* |
| *Hyphodontia* / *Xylodon* | Many species moved, but the old genus was divided among several genera, and the two sit in different families |
| *Roridomyces* / *Mycena* | Only unpublished data place it back in *Mycena* |
| *Filoboletus* / *Mycena* | Sources disagree about where its species belong |

- **R3. Hand check.** 50 gap species drawn at random (seed 2026) and looked up in Index Fungorum, MycoBank and
  GenBank. How many have an ITS sequence under another name?

  *Result, 23 December 2026.* `handcheck_helper.py` found one: *Hyphoderma obtusum* (AY463422, 99 bp). Of the four it could not
  settle, *Cortinarius steglichii* was described with an ITS phylogeny in 2024 (doi:10.1007/s11557-024-01983-z), so it counts
  as a yes. *Agaricus codiophorus*, *Corticium microscopicum* and *Sclerotium dothideoides* could not be settled. The answers, and
  who confirmed them, are in `prelock/handcheck_50_final.tsv`. Species that could not be settled count as having a sequence, so
  the limit in K2 is applied to the worst case.

## 7. Main test

For each genus on the list, the **gap share** is its number of gap species divided by its number of listed
species. The test statistic is

    T = average gap share of the genera that hold at least one target cluster

Each genus counts once, however many clusters it holds. This keeps a few large genera, or one species split into
many clusters, from deciding the result. *Sugiyamaella castrensis*, a yeast whose catalogue row gives the class
Agaricomycetes and the genus *Subulicystidium*, is left out of all counts.
With that and the joined genera, the main list has 387 genera and 1,455 species.

**Chance level.** The gap shares are shuffled between genera that have the same lifestyle and a similar size
(about five at a time, in order of number of listed species; genera tied in size stay together). T is recomputed
9,999 times. The p-value is one-sided. Both conditions matter: large genera are more likely to be found and more
likely to have gap species, and wood fungi are hard to find in soil whatever their gap share.

**Lifestyle groups** (`genus_groups.tsv`, from `make_groups.py` and FungalTraits, Põlme et al. 2020):

| Group | Primary lifestyle in FungalTraits |
|---|---|
| Root partner | ectomycorrhizal, arbuscular mycorrhizal |
| Ground saprotroph | soil, litter, dung or unspecified saprotroph |
| Wood saprotroph | wood saprotroph |
| Other | everything else |

FungalTraits has 361 of the 392 Agaricomycetes genera. For the other 31, in order: a decision in
`genus_decisions.tsv` with its reason (usually the lifestyle of the genus the species was in before it was
renamed), or the group that at least two thirds of the family has in FungalTraits.

**Can it tell the answers apart?** Simulated on the real counts, 392 Agaricomycetes genera with 461 gap species in 134
of them, 1,000 surveys per cell, with wood and other genera five times harder to find than the rest
(`prelock_check_v3.py`):

| Target clusters | False alarms | Says yes if 25% come from gap species | if 50% | if 75% |
|---|---|---|---|---|
| 50 | 5% | 25% | 61% | 91% |
| 100 | 6% | 36% | 80% | 98% |
| 200 | 5% | 49% | 96% | 100% |
| 400 | 5% | 68% | 100% | 100% |

With 100 target clusters the test finds a true share of one half four times in five, and a share of one quarter about
one time in three. Ignoring lifestyle gave the same results on these counts, so the lifestyle groups are a safeguard
and not what makes the test work.

**Raw overlap is never reported alone.** In the same kind of simulation, with *none* of the target clusters
coming from gap species, there were still enough gap species in the right genera to "explain" about 60% of 200
clusters.

## 8. Decision rules

**Stop before the main test if:**

- **K1.** No combination in section 6 passes the rule. The method does not hold on Chilean species.
- **K2.** R3 finds that more than 10 of the 50 gap species do have an ITS sequence. Fix the names, recount and
  repeat R3 with a new draw. If 10 or fewer do, the list is used as it is.
- **K3.** There are fewer than 100 target clusters in Agaricomycetes genera that are on the Chilean list. Report "not enough data". The same
  analysis with each cluster assigned to the genus of its best hit may then be shown, labelled exploratory.

**Main result:**

| Outcome | What we say | What we do not say |
|---|---|---|
| **Yes:** p <= 0.05 | Unnamed sequences sit in genera with unsequenced Chilean species more than chance predicts. The list is a useful guide to what to sequence first. | That any sequence is a given species, or what share of them are |
| **No:** p > 0.05 | The list does not predict where unnamed sequences fall. No sequencing shortlist is claimed from this test. | That none of them are on the list. With 100 clusters the test misses a true share of one quarter about two times in three. |

**In both cases** we report the floor. For each genus, take the number of target clusters minus the number of gap
species, or zero if that is negative, and add these up. At least this many target clusters cannot be gap species,
because their genera do not have enough of them.

## 9. Secondary results

These are described, not used to decide anything.

1. The main test on the second group of classes (section 4).
2. **Names against the list.** Among clusters given a species name, the share whose name is recorded in Chile,
   for (a) the three-outcome identification and (b) best hit at 97% and at 98.5%. Of most interest are names the
   fixed cutoffs give and the method withholds. If the method is right to withhold them, they should be on the list less
   often than the names both give.
3. The main test with the 530 similar-name species added to the gap, with clusters at 97%, for each dataset
   alone, and with each genus weighted by its number of target clusters.
4. A shortlist of gap species by genus, only if the main result is *yes*.
5. The main test with *Dermocybe* joined to *Cortinarius* and the reference sequences named *Amarrendia* removed. Each genus
   counts once in the main test, so this should change the number of target clusters more than the result.

## 10. Settled before locking

| | Item | Outcome |
|---|---|---|
| 1 | Definition of a target | *below98.5* with a genus budget of 0.20 (section 6) |
| 2 | Hand check of 50 gap species | Section 6, and `prelock/handcheck_50_final.tsv` |
| 3 | D3 | Dropped, the reads are ITS1 |
| 4 | `genus_decisions.tsv` | The two marked UNSURE, *Omphalia* and *Pellicularia*, hold one listed species each and stay as they are |
| 5 | `genus_map_final.tsv` | 21 genera joined into 9, each with its published source |
| 6 | Terms of use of mycoBaseCL | The licence field says CC BY 4.0 and another field says not-for-profit use only. This use is not for profit, and the catalogue is cited |
| 7 | Scripts for the main test | Tried on made-up reads with a known answer: both read directions, reads with and without primers, poor read ends, a bacterial library, a planted link, no link, and too few targets. Each case was run once and gave the right answer |

## 11. Limits

- **A yes is not proof.** Poorly studied genera have more unsequenced names *and* more undescribed species.
  Either could put unnamed sequences there, and this test cannot separate them.
- **Clusters are not species.** Variation within one genome or species can split a species into several
  clusters, which raises the floor. The main test counts each genus once, so it is less affected. The 97% rerun shows how much this matters.
- **The error rates are promised for sequences like the calibration set.** UNITE holds few southern
  *Nothofagus* fungi. R1 tests this on the Chilean species it does hold, not on those it lacks.
- **The catalogue is a list of records, not a census.** A genus with no gap species may simply be unstudied.
- **A named reference can be misidentified.** Rule 3 of section 5.4 takes names as they stand.
- **Two studies are not all of Chile.** D1 and D2 come from temperate forest. Gap species from other places
  could not have been found.

## 12. No retuning, and the record

After locking, no dataset, threshold, group or rule changes. A change needs a new version of this file, dated,
with the reason, and the results under the old version are still reported.

At locking, `lock_protocol.py` writes `protocol_hashes.txt` with the SHA-256 of this file, every script and table, the
summaries of all trials, the hand check, the list of runs, and the reference files. `main_test.py` checks all of them and does
not start if one has changed. The folder is committed, tagged `protocol-v1.0` and archived before any read of D1 or D2 is
downloaded.

If the code stops with an error, the error may be fixed and the fix is reported. A fix may not change a rule in this file.

## 13. How the drafts changed

All of this happened on 23 December 2026, before any read of D1 or D2 was opened.

| Draft | Change |
|---|---|
| 0.2 | New test in section 7. The first version compared the number of matches with a random draw of gap species. With the real counts it almost never said yes, even when it should have, because gap species are bunched into 134 genera and a random draw spreads them over many more |
| 0.3 | Lifestyle split into four groups instead of two, because nearly half of the genera are wood fungi, which soil surveys rarely find |
| 0.4 | Real numbers in section 7, and the rule by which the rehearsal chooses the definition of a target |
| 0.5 | First rehearsal reported and corrected (section 6). Written after seeing that result |
| 0.6 | Failed run recorded, and the rule for joining genera fixed |
| 0.7 | Run without the genus map added, genus map finished, primers and plots of D1 added from the paper |
| 0.8 | Run with an older copy of the map recorded, rule for D3 set before looking at it, section 9 item 5 added |
| 0.9 | Deciding run reported, definition written into section 5, D3 dropped, first results of the hand check |
| 1.0 | Handling of reads written out in full (section 5.1), D2 samples and primers added, K3 counts only targets in genera on the list, second look covers all fungi. The control checklist of another country was replaced by the comparison in section 9 item 2 |
