# Literature context through 30 December 2026

**Priority remains open for the direct 285-torque smearing fit and the specific conditional intersections.** Public predecessors already cover a Gaussian Eöt-Wash recast, the Super-K DP method, coloured suppression, the trade-off and the LVK-to-scalar argument. No broad first-discovery claim is justified.

## Search record

The live [INSPIRE](https://inspirehep.net/) and [arXiv](https://arxiv.org/) queries ran on 30 December 2026 at 18:48 UTC. Citation and issue searches followed at 19:01 UTC. The date filters were `date < 2026-12-31` and `submittedDate:[199001010000 TO 202612302359]`. Only records indexed by the actual query time were accessible. Index delays, diacritics, vocabulary, source revisions, nonindexed work and the rest of the day remain limitations.

[priority.py](src/priority.py) retained exact URLs, times, identifiers and titles in [data/search](data/search/). Each query requests up to 50 records. All returned totals were below the cap. The strings below were combined with AND in each service's general metadata search. Different search semantics give different counts.

| File suffix | Terms | INSPIRE | arXiv |
|---|---|---:|---:|
| 00 | gravity, smearing, decoherence | 5 | 1 |
| 01 | gravity, torsion, smearing | 0 | 1 |
| 02 | Diosi, Super-Kamiokande | 0 | 0 |
| 03 | postquantum, gravity, diffusion | 1 | 2 |
| 04 | XENONnT, gravity, decoherence | 0 | 0 |
| 05 | Eot-Wash, collapse | 0 | 0 |
| 06 | gravity, Pathfinder, diffusion | 1 | 2 |
| 07 | gravity, smeared, Newtonian | 15 | 6 |
| 08 | gravity, Super-Kamiokande, collapse | 4 | 0 |
| 09 | gravity, classical, Braccini | 4 | 3 |
| 10 | gravity, Oppenheim, Sajjad | 2 | 3 |

[related.py](src/related.py) found 2 INSPIRE records citing Oppenheim–Sajjad, 0 citing Braccini et al., 16 citing XENONnT and 13 citing Lee after the topical filter in [the Lee query](data/search/cites-2002.11761.json). Publication dates on citation records can precede a later revision containing a citation. Three GitHub searches over OpenRSI physics-commons returned 2, 0 and 7 issues respectively. [Search log](logs/search.txt) and [citation log](logs/related.txt) record totals. Titles were screened, with targeted full-text checks of the closest documents. For example, [arXiv:2610.25994, Appendix F](https://arxiv.org/abs/2610.25994) takes the 38.6 µm Yukawa range as a benchmark, and [arXiv:2611.17642](https://arxiv.org/abs/2611.17642) considers monitoring and feedback beyond a single local model.

## Attribution and remaining claims

- [Lee et al.](https://arxiv.org/abs/2002.11761) and [Lee's dissertation](https://digital.lib.washington.edu/researchworks/bitstreams/6013936a-da00-42b7-ba0a-4dff0cb05bf8/download) established the apparatus, Fourier–Bessel response, measured torques and Newtonian and Yukawa fits. Their 38.6 µm range refers to a gravitational-strength Yukawa potential.
- A supplementary web search found [Informatico.ai, T.05, *Does Gravity Entangle? Three Channels, One Question*](https://informatico.ai/timegravity/t05/). The page reports **33.1 µm** from projecting the Gaussian wedge deficit onto Yukawa templates and comparing with Lee’s signed Table 11.4 limits. The linear grid gives 33.6 µm. The earlier 44 µm estimate was superseded. [T.06](https://informatico.ai/timegravity/t06/) already places that upper scale beside radiation and acceleration bounds. It describes a projection with several weightings and explicitly distinguishes a raw torque refit. It contains the Gaussian vertical response and a wedge calculation. Its metadata says 9 November 2026, but the live text mentions later work. The date of the specific passage is unverified. The fetched page hashed to `2540c8a7dfe00fc906e527c7702f6f670cabb211388a47f3e251c1b40febcffd`. This public overlap rules out treating either the kernel formula or a tens-of-µm Gaussian estimate as a secure priority claim.
- [Braccini, Panella, Serafini, Bose and Oppenheim, 27 November 2026](https://arxiv.org/abs/2611.38148) discuss the force test, a special α = −1 recast near 27 µm, and the **1.05 mm** Gaussian sphere benchmark. [Piccione](https://arxiv.org/abs/2511.00644) covers optimal distributions. Those works establish much of the motivation.
- [Oppenheim, Sparaciari, Šoda and Weller-Davies](https://arxiv.org/abs/2203.01982) establish the decoherence–diffusion trade-off. [Oppenheim and Sajjad v2, 17 September 2026](https://arxiv.org/abs/2605.05375v2) derive the gravitational-wave constraint, LPF comparison and a full-positivity scalar floor. Equation 101 gives the direct coefficient used here. That paper discusses the integrated-energy problem. See also the earlier [Grudka et al.](https://arxiv.org/abs/2402.17844) on running and [Janse et al.](https://arxiv.org/abs/2403.08912) on experimental diffusion bounds.
- [Donadi et al.](https://www.nature.com/articles/s41567-020-1008-4), [XENONnT](https://arxiv.org/abs/2506.05507v2) and the [recent DP review](https://arxiv.org/abs/2610.35608) provide the radiation context. [Adler and Vinante](https://arxiv.org/abs/1801.06857) discuss bulk heating and spectral suppression. Related coloured-noise windows appear in non-peer-reviewed [#7443](https://github.com/OpenRSI-Foundation/physics-commons/issues/7443) and [#14860](https://github.com/OpenRSI-Foundation/physics-commons/issues/14860).
- **Prior Super-K claim.** [TianyuCodings, OpenRSI #11742](https://github.com/OpenRSI-Foundation/physics-commons/issues/11742), opened 28 December 2026, uses SK-I Figs. 10 and 12, 377 events, pair conversion on oxygen and no background subtraction. Its 16–88 MeV estimate starts at **7.31 nm at 95%**. The [public issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/11742) also discusses Borexino and stronger model-dependent estimates. These claims are non-peer-reviewed and the stronger results were not verified here. The present 20–80 MeV variant confirms the scale subject to detector assumptions. Super-K data credit belongs to [Bays et al.](https://arxiv.org/abs/1111.5031).

The extended search also located [Lee et al. on the Fourier–Bessel method](https://doi.org/10.1088/1361-6382/abebf2), [Piccione’s GPSL comparison](https://arxiv.org/abs/2602.19377), [Mohanta and Shikano’s torsion-balance benchmarks](https://arxiv.org/abs/2608.26096) and [Sperzel’s November 2026 preprint](https://hexagonmath.org/pdf/2611.00594v1). The latter already tests Gaussian covariant classical–quantum gravity with XENONnT using a different near-light-cone argument. These works further limit conceptual priority. [LVK’s updated O1–O4c1 analysis](https://arxiv.org/abs/2608.23477) is newer than the O1–O4a data used for replication.

I found no indexed predecessor in this search that directly fits Lee A.1 for all three densities or reports these specific Super-K × LPF and Super-K × LVK numbers together with the $c/R_0$ sensitivity test. The proposed combinations were specified for replication. Absence from the search cannot demonstrate novelty or journal suitability.

See also [the bibliography](references.bib) for the geodesic deviation, minimum-noise, correlation, pendulum, heating and feedback studies discussed in the paper. The T.05 passage is credited for overlap, without a verified date of insertion. The near-cone scalar argument of Sperzel assumes invariant weights under boosts. Its tensor estimate also uses assumptions about stress and the keV propagator. Neither proposed exclusion has been independently established by this calculation.
