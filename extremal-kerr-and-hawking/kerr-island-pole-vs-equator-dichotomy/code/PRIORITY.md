# Priority and attribution, 30 December 2026

The INSPIRE counts below describe a dated search. References were supplemented on 31 December 2026.

**Finding.** The original search and subsequent literature review located earlier work on every major ingredient and on the expectation of containment. I did not identify an external paper in the screened results with these specific four-dimensional, angle-resolved superradiant contact numbers. The integrated note and The angular note already contain the field mixtures and the numerical discovery. No priority claim follows from this search.

## Direct checks of the closest literature

* [Almheiri, Mahajan, Maldacena and Zhao](https://arxiv.org/abs/1908.10996) derive a semiclassical Page curve in a two-dimensional gravity and bath construction. [Almheiri, Mahajan and Maldacena](https://arxiv.org/abs/1910.11077) address exterior islands. The four-author work below with Engelhardt, Marolf and Maxfield is a separate paper.
* [Hashimoto, Iizuka and Matsuo](https://arxiv.org/abs/2004.05863) treat Schwarzschild. [Xuanhua Wang, Ran Li and Jin Wang](https://arxiv.org/abs/2101.06867) treat Reissner–Nordström. [Karananas, Kehagias and Taskas](https://arxiv.org/abs/2101.00024) study planar linear-dilaton black holes. Each provides precedent for island calculations beyond a purely two-dimensional black-hole background. Their results do not give a four-dimensional Kerr angular contact order.
* [Liqiang Wang and Ran Li](https://arxiv.org/pdf/2406.13949#page=6) reduce Kerr scalar dynamics near the horizon and assume Hawking dominance at small rotation. [Ming-Hui Yu and Xian-Hui Ge](https://arxiv.org/pdf/2510.24006#page=3) treat Kerr–Newman with an effective two-dimensional s-wave entropy calculation. Both neglect matter backreaction. [Das, Awal and Phukon](https://arxiv.org/abs/2602.03366) study Kerr–AdS phase structure and Page curves with baths. [Yu, Lu, Ge and Sin](https://arxiv.org/abs/2112.14361) already combine islands and superradiance in rotating BTZ.
* [Soumen Pari, §4 and introduction](https://arxiv.org/pdf/2611.32438#page=7) studies one-sided collapse, neglects backreaction and assumes Hawking dominance for a reduced scalar channel. For nonextremal Kerr the far cutoff gives an interior boundary and the near cutoff an exterior one. That change of subsystem differs from an angular contact with a marginal surface as spin varies at fixed cut.
* [Yoshinori Matsuo](https://arxiv.org/abs/2407.20921) already argued for generic interior islands in evaporation. [Eqs. (4.55)–(4.58)](https://arxiv.org/pdf/2407.20921#page=32) include rotation in the co-moving frame. A maximum principle with a specific Kerr operator sharpens a pre-existing expectation.
* [Frolov and Page, Eqs. (21)–(26)](https://arxiv.org/pdf/gr-qc/9302017#page=7) give both scattering branches including the fermionic occupation factor. [Nian](https://arxiv.org/abs/1912.13474) treats photon evolution and [subsequent Kerr information questions](https://arxiv.org/abs/2312.14287). [Perez-Gonzalez, Fig. 4](https://arxiv.org/pdf/2502.04430#page=9) calculates Kerr Page curves for Standard Model species plus gravitons and discusses superradiant area growth. The local entropy profile and pole-versus-equator contacts are additional questions.
* [Almheiri, Engelhardt, Marolf and Maxfield](https://arxiv.org/abs/1905.08762) establish the importance of large entropy gradients in evaporation. [Penington §2.4](https://arxiv.org/pdf/1905.08255#page=29) discusses greybody factors and explicitly identifies the difficulty of locating the QES. [Kruthoff, Mahajan and Murdia](https://arxiv.org/abs/2106.10287) study a partially transmitting interface. [Hollowood, Kumar, Legramandi and Talwar](https://arxiv.org/abs/2111.02248) show how reflected radiation affects island positions. These works motivate the model without fixing its angular entropy density.
* [Bousso and Wildenhain](https://arxiv.org/abs/2006.16289) discuss the interpretation of gravitational Page calculations and [cosmological island criteria](https://arxiv.org/abs/2202.05278). The authors of [Island Finder and Entropy Bound](https://arxiv.org/abs/2101.11648) are Bousso and Shahbazi-Moghaddam. [Bousso and Penington](https://arxiv.org/abs/2312.03078) exhibit islands far outside the horizon for a different choice of high-angular-momentum modes in Schwarzschild. A universal event-horizon prohibition would overstate what has been shown here.
* [Wall](https://arxiv.org/abs/1105.3445) gives a generalized second law for causal horizons under specified field-algebra assumptions. Applying it to the relevant radiation algebra, the QES derivative and gravitational edge degrees of freedom needs independent justification.
* [Teukolsky and Press, 1974](https://adsabs.harvard.edu/pdf/1974ApJ...193..443T) provide the scattering and amplification context. [Page, 1976](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.14.3260) computed rotating-hole massless emission. [Page, 2013](https://arxiv.org/abs/1301.4995) treats the time dependence of radiation entropy for an initially pure evaporating hole, with numerical estimates in the nonrotating case. Neither paper contains the angular QES switch.

## Archived INSPIRE queries from the original run

[The collector](src/literature.py) stores UTC timestamps, URLs, query text, hit totals, identifiers and titles in [literature/](literature/). The [Kerr title query](literature/search0.json) returned six records including the de Sitter and AdS cases. Searches combining superradiance with islands or quantum extremal surfaces and combining Kerr with the exact quantum-extremal-surface phrase returned zero under the particular field syntax. The title query on exterior islands returned two. Variants of hyphenation, date indexing, abstract coverage and full-text-only mentions make a null search weak evidence. The 2020–2026 date filter uses INSPIRE indexing, which can include a 2019 preprint published later.

| Seed | Forward results screened | Restriction |
|---|---:|---|
| [Pari](literature/forward-2611.32438.json) | 0 | All indexed citations |
| [Matsuo](literature/forward-2407.20921.json) | 5 | All |
| [Wang–Li](literature/forward-2406.13949.json) | 20 | All |
| [Yu–Ge](literature/forward-2510.24006.json) | 8 | All |
| [Rotating BTZ](literature/forward-2112.14361.json) | 61 | All |
| [Hollowood et al.](literature/forward-2111.02248.json) | 24 | All |
| [Almheiri et al.](literature/forward-1905.08762.json) | 18 | Kerr, rotating or superradiant title, or superradiance abstract |
| [Penington](literature/forward-1905.08255.json) | 18 | Same restriction |
| [Page 2013](literature/forward-1301.4995.json) | 17 | Same restriction |

The screen is title and abstract oriented, with targeted PDF checks. It is not a full-text review of every citing paper. Recent arXiv deposits can precede INSPIRE citation indexing. No “first”, publication acceptance or solution of Pari's complete problem is claimed.
