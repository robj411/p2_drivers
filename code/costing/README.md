The Costing Model
================

- [1 Parameters](#1-parameters)
- [2 Preparedness costs](#2-preparedness-costs)
  - [2.1 BPSV advance R&D](#21-bpsv-advance-rd)
  - [2.2 BPSV investigational reserve](#22-bpsv-investigational-reserve)
  - [2.3 SSV capacity reservation](#23-ssv-capacity-reservation)
  - [2.4 Enabling activities](#24-enabling-activities)
- [3 Response cost equation](#3-response-cost-equation)
  - [3.1 Risk-adjusted R&D cost per candidate
    calculation](#31-risk-adjusted-rd-cost-per-candidate-calculation)
    - [3.1.1 SSV](#311-ssv)
    - [3.1.2 BPSV](#312-bpsv)
  - [3.2 Procurement cost calculation](#32-procurement-cost-calculation)
    - [3.2.1 SSV](#321-ssv)
    - [3.2.2 BPSV](#322-bpsv)
  - [3.3 Delivery Cost Equation](#33-delivery-cost-equation)
    - [3.3.1 SSV](#331-ssv)
    - [3.3.2 BPSV](#332-bpsv)
- [4 SSV delivery](#4-ssv-delivery)
  - [4.1 Timing](#41-timing)
  - [4.2 Production](#42-production)
  - [4.3 Allocation](#43-allocation)
  - [4.4 Delivery](#44-delivery)
- [5 BPSV delivery](#5-bpsv-delivery)
  - [5.1 Timing](#51-timing)
  - [5.2 Production](#52-production)
  - [5.3 Allocation](#53-allocation)
  - [5.4 Delivery](#54-delivery)
- [6 Parameter samples](#6-parameter-samples)
- [7 Contributors](#7-contributors)
- [8 References](#8-references)

<!-- # Figures (temporary) {.unlisted .unnumbered} -->

This document describes the costing model that is used in the CEPI
application. It computes the costs of vaccine technology in preparedness
and outbreak response, as well as delivery profiles of vaccines by
country income level.

# 1 Parameters

| Math notation | Code | Description | Distribution | Parameters | Source |
|:--:|:--:|:--:|:--:|:--:|:--:|
| $N^{\text{(BPSV)}}$ | n_bpsv_candidates | Total number of BPSV candidates in pipeline  | Constant | 14 | See Section <a href="#bpsv-advance-rd">2.1</a> |
| $P_0^{\text{(BPSV)}}$ | pos_0 | Probability of success; preclinical | Multinomial | 0.40, 0.41, 0.41, 0.42, 0.48, 0.57 | Gouglas et al. (2018) |
| $P_1^{\text{(BPSV)}}$ | pos_1 | Probability of success; Phase 1 | Multinomial | 0.33, 0.40, 0.50, 0.68, 0.70, 0.72, 0.74, 0.77, 0.81, 0.90 | Gouglas et al. (2018) |
| $P_2^{\text{(BPSV)}}$ | pos_2 | Probability of success; Phase 2 | Multinomial | 0.22, 0.31, 0.33, 0.43, 0.46, 0.54, 0.58, 0.58, 0.74, 0.79 | Gouglas et al. (2018) |
| $P_3^{\text{(BPSV)}}$ | pos_3 | Probability of success; Phase 3 | Uniform | 0.4, 0.8 | Lo et al. (2020) |
| $Y_0^{(B)}$ | duration_0 | Ordinary preclinical duration; years | Multinomial | 1, 2 | CEPI (2022) |
| $Y_1^{(B)}$ | duration_1 | Ordinary Phase 1 duration; years | Multinomial | 1, 2 | CEPI (2022) |
| $Y_2^{(B)}$ | duration_2 | Ordinary Phase 2 duration; years | Constant | 2 | CEPI (2022) |
| $Y_3^{(B)}$ | duration_3 | Ordinary Phase 3 duration; years | Multinomial | 3, 4 | CEPI (2022) |
| $Q^{\text{(SSV)}}$ | q_ssv_successes | Probability of N or more SSV successes | Constant | 0.9 | Model choice |
| $n^{\text{(SSV)}}$ | n_ssv_successes | Number of SSV successes | Constant | 5 | Model choice |
| $X_0$ | covid_ssv_0 | COVID-19 candidates failed at preclinical | Constant | 33 | Linksbridge SPC (2025) |
| $X_1$ | covid_ssv_1 | COVID-19 candidates failed at Phase 1 | Constant | 20 | Linksbridge SPC (2025) |
| $X_2$ | covid_ssv_2 | COVID-19 candidates failed at Phase 2 | Constant | 8 | Linksbridge SPC (2025) |
| $X_3$ | covid_ssv_3 | COVID-19 candidates failed at Phase 3 | Constant | 8 | Linksbridge SPC (2025) |
| $X_4$ | covid_ssv_4 | COVID-19 candidates successful | Constant | 27 | Linksbridge SPC (2025) |
| $Y^{(200)}$ | years_200 | Years of R&D to 200-day readiness | Constant | 5 | Model choice |
| $Y^{(100)}$ | years_100 | Years of R&D to 100-day readiness | Constant | 15 | Model choice |
| $E$ | cost_enab | Enabling activities; million USD per year | Constant | 700 | CEPI (2021) |
| $W_{0}^{365}$ | weeks_P0_365 | Reactive preclinical duration (365); weeks | Constant | 14 | CEPI (2022) |
| $W_{0}^{200}$ | weeks_P0_200 | Reactive preclinical duration (200 days); weeks | Constant | 5 | CEPI (2022) |
| $W_{0}^{100}$ | weeks_P0_100 | Reactive preclinical duration (100 days); weeks | Constant | 5 | CEPI (2022) |
| $W_{1}^{365}$ | weeks_P1_365 | Reactive Phase 1 duration (365); weeks | Constant | 0 | CEPI (2022) |
| $W_{1}^{200}$ | weeks_P1_200 | Reactive Phase 1 duration (200 days); weeks | Constant | 0 | CEPI (2022) |
| $W_{1}^{100}$ | weeks_P1_100 | Reactive Phase 1 duration (100 days); weeks | Constant | 0 | CEPI (2022) |
| $W_{2}^{365}$ | weeks_P2_365 | Reactive Phase 2 duration (365); weeks | Constant | 19 | CEPI (2022) |
| $W_{2}^{200}$ | weeks_P2_200 | Reactive Phase 2 duration (200 days); weeks | Constant | 7 | CEPI (2022) |
| $W_{2}^{100}$ | weeks_P2_100 | Reactive Phase 2 duration (100 days); weeks | Constant | 0 | CEPI (2022) |
| $W_{3}^{365}$ | weeks_P3_365 | Reactive Phase 3 duration (365); weeks | Constant | 18 | CEPI (2022) |
| $W_{3}^{200}$ | weeks_P3_200 | Reactive Phase 3 duration (200 days); weeks | Constant | 15 | CEPI (2022) |
| $W_{3}^{100}$ | weeks_P3_100 | Reactive Phase 3 duration (100 days); weeks | Constant | 8 | CEPI (2022) |
| $T_0^{(e)}$ | cost_0_ex | R&D cost, preclinical, experienced manufacturer; USD | Exponential | 24213683 | Gouglas et al. (2018) |
| $T_0^{(n)}$ | cost_0_inex | R&D cost, preclinical, inexperienced manufacturer; USD | Inverse Gaussian | 7882792, 13455907 | Gouglas et al. (2018) |
| $T_1^{(e)}$ | cost_1_ex | R&D cost, Phase 1, experienced manufacturer; USD | Inverse Gaussian | 15339198, 8076755 | Gouglas et al. (2018) |
| $T_1^{(n)}$ | cost_1_inex | R&D cost, Phase 1, inexperienced manufacturer; USD | PearsonV | 2.2774, 9799081 | Gouglas et al. (2018) |
| $T_2^{(e)}$ | cost_2_ex | R&D cost, Phase 2, experienced manufacturer; USD | Log normal | 28297339, 24061641 | Gouglas et al. (2018) |
| $T_2^{(n)}$ | cost_2_inex | R&D cost, Phase 2, inexperienced manufacturer; USD | Inverse Gaussian | 17124622, 35918793 | Gouglas et al. (2018) |
| $T_3^{(e)}$ | cost_3_ex | R&D cost, Phase 3, experienced manufacturer; USD | PearsonV | 1.3147, 51397313 | Gouglas et al. (2018) |
| $T_4$ | cost_lic | Licensure cost, 2018; USD | Constant | 287750 | Gouglas et al. (2018) |
| $\pi$ | inflation | Inflation (2018 t0 2025) | Constant | 0.28000000000000003 | U.S. BLS (2025) |
| $\omega$ | inex_weight | Share of manufacturers that are inexperienced | Constant | 0.8571428571428571 | See Table <a href="#tab:inex">2.1</a> |
| $r$ | discount | Discount rate | Uniform | 0.02, 0.06 | Glennerster et al. (2023) |
| $A_4$ | bpsv_inv_res | Size of BPSV investigational reserve, doses | Constant | 100000 | Model choice |
| $A_1$ | cost_bpsv_res | Annual BPSV reservation cost from recurrent cold chain storage, USD per dose | Constant | 9.9636062346185397E-3 | Griffiths et al. (2021) |
| $A_5$ | bpsv_res_upfront | BPSV reserve upfront cost for cold chain equipment, USD per dose | Constant | 0.11315462182116488 | Griffiths et al. (2021) |
| $Y_{rep}$ | bpsv_replenishment | Years after which BPSV doses are to be replaced | Constant | 3 | World Health Organization (2019) |
| $A_2$ | cost_capres | Advanced capacity reservation fee; USD per dose per year | Constant | 0.53169230769230769 | Pfizer (2023) |
| $A_3$ | hic_cap_res | Reserved capacity for HIC, billions | Constant | 0.5 | See Section <a href="#ssv-capacity-reservation">2.3</a> |
| $S_U$ | cost_un | SSV procurement price, reactive capacity; USD per dose | Constant | 18.9392 | Linksbridge SPC (2025) |
| $G$ | cost_cogs | Drug substance cost; USD per dose | Constant | 4.68 | Kazaz et al. (2021) |
| $M_p$ | profit | Profit margin, fraction | Constant | 0.2 | U.S. Government Accountability Office (2017) |
| $M_f$ | cost_ff | Fill/finish cost, fraction of COGS | Constant | 7.1999999999999995E-2 | Kis (2021) |
| $M_t$ | cost_travel | Cost to transport product, fraction of COGS | Constant | 0.1 | Gotham et al. (2019) |
| $M_G$ | man_glo | Global annual manufacturing volume; billion doses | Constant | 15 | Linksbridge SPC (2025) |
| $M_C$ | man_curr | Current annual manufacturing volume; billion doses | Constant | 9 | Linksbridge SPC (2025) |
| $\lambda$ | final_vaccine_coverage | Final vaccine coverage, proportion of population | Constant | 0.8 | Model choice |
| $\delta$ | vaccine_wastage | Fraction of vaccines expected to go to waste | Constant | 0.1 | Griffiths et al. (2021) |
| $N^{\text{(boost)}}$ | n_boosters | Number of boosters given, one per year | Constant | 2 | Model choice |
| $I_0$ | week_trans_start | Facility transition start; weeks before vaccine approval | Constant | 7 | Model choice |
| $I_R$ | weeks_init_res | Weeks to initial manufacturing for reserved infrastructure | Constant | 12 | Kis and Rizvi (2021) |
| $I_{E,0}$ | weeks_init_ex_nb | Weeks to initial manufacturing when there’s no BPSV for existing and unreserved infrastructure | Constant | 30 | Kis and Rizvi (2021) |
| $I_{E,1}$ | weeks_init_ex_bp | Weeks to initial manufacturing when there’s BPSV for existing and unreserved infrastructure | Constant | 12 | Kis and Rizvi (2021) |
| $I_B$ | weeks_init_bui | Weeks to initial manufacturing for newly built infrastructure | Constant | 48 | Kis and Rizvi (2021),Feddema2023 |
| $C_R$ | weeks_scale_res | Weeks to scale up to full capacity for reserved infrastructure | Constant | 10 | Vaccines Europe (2024) |
| $C_E$ | weeks_scale_ex | Weeks to scale up to full capacity for unreserved existing infrastructure | Constant | 16 | Vaccines Europe (2024) |
| $C_B$ | weeks_scale_bui | Weeks to scale up to full capacity for newly built infrastructure | Constant | 16 | Vaccines Europe (2024) |
| $V_{L; 0}$ | cost_lic_0 | Cost of vaccine delivery at start up (0–10%) in LIC; USD per dose | Triangular | 1, 1.5, 2 | See Table <a href="#tab:delcosts">3.1</a> |
| $V_{L; 11}$ | cost_lic_11 | Cost of vaccine delivery during ramp up (11–30%) in LIC; USD per dose | Triangular | 0.75, 1, 1.5 | See Table <a href="#tab:delcosts">3.1</a> |
| $V_{L; 31}$ | cost_lic_31 | Cost of vaccine delivery at scale (31% and over) in LIC; USD per dose | Triangular | 1, 2, 4 | See Table <a href="#tab:delcosts">3.1</a> |
| $V_{LM; 0}$ | cost_lmic_0 | Cost of vaccine delivery at start up (0–10%) in LMIC; USD per dose | Triangular | 3, 4.5, 6 | See Table <a href="#tab:delcosts">3.1</a> |
| $V_{LM; 11}$ | cost_lmic_11 | Cost of vaccine delivery during ramp up (11–30%) in LMIC; USD per dose | Triangular | 2.25, 3, 4.5 | See Table <a href="#tab:delcosts">3.1</a> |
| $V_{LM; 31}$ | cost_lmic_31 | Cost of vaccine delivery at scale (31% and over) in LMIC; USD per dose | Triangular | 1.5, 2, 2.5 | See Table <a href="#tab:delcosts">3.1</a> |
| $V_{UM; 0}$ | cost_umic_0 | Cost of vaccine delivery at start up (0–10%) in UMIC; USD per dose | Triangular | 6, 9, 12 | See Table <a href="#tab:delcosts">3.1</a> |
| $V_{UM; 11}$ | cost_umic_11 | Cost of vaccine delivery during ramp up (11–30%) in UMIC; USD per dose | Triangular | 4.5, 6, 9 | See Table <a href="#tab:delcosts">3.1</a> |
| $V_{UM; 31}$ | cost_umic_31 | Cost of vaccine delivery at scale (31% and over) in UMIC; USD per dose | Triangular | 3, 4, 5 | See Table <a href="#tab:delcosts">3.1</a> |
| $V_{H; 0}$ | cost_hic_0 | Cost of vaccine delivery at start up (0–10%) in HIC; USD per dose | Triangular | 30, 40, 75 | See Table <a href="#tab:delcosts">3.1</a> |
| $V_{H; 11}$ | cost_hic_11 | Cost of vaccine delivery during ramp up (11–30%) in HIC; USD per dose | Triangular | 30, 40, 75 | See Table <a href="#tab:delcosts">3.1</a> |
| $V_{H; 31}$ | cost_hic_31 | Cost of vaccine delivery at scale (31% and over) in HIC; USD per dose | Triangular | 30, 40, 75 | See Table <a href="#tab:delcosts">3.1</a> |
| $N_{HIC}^{(0)}$ | pop_hic_0 | Population, HIC (2025) | Constant | 1267864200 | UN (2024) |
| $N_{UMIC}^{(0)}$ | pop_umic_0 | Population, UMIC (2025) | Constant | 2820990900 | UN (2024) |
| $N_{LMIC}^{(0)}$ | pop_lmic_0 | Population, LMIC (2025) | Constant | 3335966100 | UN (2024) |
| $N_{LIC}^{(0)}$ | pop_lic_0 | Population, LIC (2025) | Constant | 777211800 | UN (2024) |
| $N_{HIC}^{(15)}$ | pop_hic_15 | Population aged 15 and older, HIC (2025) | Constant | 1073972000 | UN (2024) |
| $N_{UMIC}^{(15)}$ | pop_umic_15 | Population aged 15 and older, UMIC (2025) | Constant | 2291421800 | UN (2024) |
| $N_{LMIC}^{(15)}$ | pop_lmic_15 | Population aged 15 and older, LMIC (2025) | Constant | 2376159400 | UN (2024) |
| $N_{LIC}^{(15)}$ | pop_lic_15 | Population aged 15 and older, LIC (2025) | Constant | 459486400 | UN (2024) |
| $N_{HIC}^{(65)}$ | pop_hic_65 | Population aged 65 and older, HIC (2025) | Constant | 257098750 | UN (2024) |
| $N_{UMIC}^{(65)}$ | pop_umic_65 | Population aged 65 and older, UMIC (2025) | Constant | 358101650 | UN (2024) |
| $N_{LMIC}^{(65)}$ | pop_lmic_65 | Population aged 65 and older, LMIC (2025) | Constant | 212911560 | UN (2024) |
| $N_{LIC}^{(65)}$ | pop_lic_65 | Population aged 65 and older, LIC (2025) | Constant | 25764820 | UN (2024) |

Notation and parametric assumptions for inputs to the costing model.
Parameters are used as follows: uniform distributions go from Parameter
1 to Parameter 2. Triangular distributions go from Parameter 1 to
Parameter 3 with a peak at Parameter 2. Multinomial distributions have
equally probable values listed individually. Exponential distributions
have as a mean Parameter 1. Inverse Gaussian distributions have as a
mean Parameter 1, and as a shape Parameter 2. Log normal distributions
have as a mean Parameter 1, and as a standard deviation Parameter 2.
PearsonV distributions have shape Parameter 1, scale Parameter 2, and
location 0. PearsonVI distributions have shape Parameters 1 and 2, scale
Parameter 3, and location 0.

# 2 Preparedness costs

We can write the total preparedness cost for scenario $s$ in year $y$,
with discount rate $r$, as

``` math
D_{s,y}^{\text{(prep)}} = \frac{1}{(1+r)^y}\left(D_s^{\text{(BP-adRD)}} + D_{s,y}^{\text{(BP-sec)}} + D_{s,y}^{\text{(BP-inv)}} + D_s^{\text{(S-cap)}} + D_{s,y}^{\text{(en)}}\right)
```

where:

- $D_s^{\text{(BP-adRD)}}$ is the R&D cost of BPSV prior to an outbreak;
  see Equation (2.1)
- $D_{s,y}^{\text{(BP-sec)}}$ is the upfront cost of securing an
  investigational reserve of 100,000 BPSV doses; see Equation (2.2)
- $D_{s,y}^{\text{(BP-inv)}}$ is the annual cost of maintaining an
  investigational reserve of 100,000 BPSV doses; see Equation (2.3)
- $D_s^{\text{(S-cap)}}$ is the cost of reserved capacity for SSV; see
  Equation (2.4)
- $D_{s,y}^{\text{(en)}}$ is the annual cost of enabling activities; see
  Equation (2.5).

We use $s=0$ to denote the business as usual (BAU) scenario, and $s=1$
for scenario S01, $s=2$ for scenario S02, and so on.

## 2.1 BPSV advance R&D

<!-- **These values match the spreadsheet results** -->

Advance R&D for BPSVs consists of Phase 0 (which we use to denote
preclinical R&D), Phase 1 and Phase 2, for which we add up costs that
depend on (a) the number of candidates, (b) the cost per phase for
experienced (those with licensure experience) and inexperienced
developers (those without), and (c) the probability of success in each
phase. The final cost, therefore, reflects the number of candidates that
progressed through the developmental pipeline.

In order to achieve one successful BPSV candidate in the event of an
outbreak, we assume that 14 are required to enter into preclinical R&D
(CEPI 2026). At present, there are seven (Table
<a href="#tab:inex">2.1</a>). We assume that the remaining seven will
come from developers without prior licensure experience.

Probabilities of success for Phase 0 and Phase 1 are
$P_0^{\text{(BPSV)}}$ and $P_1^{\text{(BPSV)}}$. The probability of
phase occurrence for Phase $i$ is:

``` math
\hat{P}_i^{(\text{BPSV})} = \begin{cases}1 & i=0 \\ 
\prod_{j=0}^{i-1}P_j^{\text{(BPSV)}} & i\in\lbrace 1,2\rbrace 
\end{cases}
```

<!-- For $N^{\text{(BPSV-1)}} = $ candidate(s), which have already been through the preclinical phase, we have -->

<!-- ```{r} -->

<!-- eqtext = '\\hat{P}_i^{(1)} = \\begin{cases}1 & i=1 \\\\  -->

<!-- \\prod_{j=1}^{i-1}P_j^{\\text{(BPSV)}} & i>1  -->

<!-- \\end{cases}' -->

<!-- printmath(eqtext) -->

<!-- ``` -->

The cost of each phase is $T_i$, a weighted average of costs of
experienced ($T_i^{(e)}$) and inexperienced ($T_i^{(n)}$) manufacturers.
Assuming that $N^{\text{(BPSV)}}=14$ candidates start in the preclinical
phase (CEPI 2026), and two have prior experience with licensure (Table
<a href="#tab:inex">2.1</a>), we take $\omega = 0.86$;

<!-- $$T_{i} = (1+\pi)(\omega T_i^{(n)} + (1-\omega)T_i^{(e)}).$$  -->

``` math
T_{i} = (1+\pi)\left(\omega T_i^{(n)} + (1-\omega)T_i^{(e)}\right)
```

where $\pi = 0.28$ is inflation from 2018 to 2025 (U.S. BLS 2025). Then
the total weighted cost for phases 0 through 2 for $N^{\text{(BPSV)}}$
candidates is

$$\begin{equation}
D_s^{\text{(BP-adRD)}} = \begin{cases}
 N^{\text{(BPSV)}}\sum_{i=0}^2 \hat{P}_i^{(\text{BPSV})}T_{i} \\; & \\; s=1 \\\\
0  \\; & \\; s\neq 1
\end{cases}
\qquad(2.1)
\end{equation}$$

| Developer               | Licensure Experience |
|:------------------------|:---------------------|
| Bharat/U Syd/ExcellGene | Yes                  |
| CPI/CalTech             | No                   |
| Intravacc               | No                   |
| IVI                     | No                   |
| Panacea/THSTI           | No                   |
| SK Bio                  | Yes                  |
| VIDO                    | No                   |

<span id="tab:inex"></span>Table 2.1: Manufacturers working on BPSV and
whether or not they have licensure experience as of February 2026 (CEPI
2026).

<div class="figure">

<img src="README_files/figure-gfm/posbpsv-1.png" alt="Risk-adjusted R&amp;D cost for 14 BPSV candidates"  />
<p class="caption">

<span id="fig:posbpsv"></span>Figure 2.1: Risk-adjusted R&D cost for 14
BPSV candidates
</p>

</div>

<!-- Target: 333 (232 304 401) -->

## 2.2 BPSV investigational reserve

<!-- **The annual cost annual is correct, at around 162 thousand, but the total cost is slightly too high** -->

Denoting the duration of Phase $i$ as $Y_i^{(B)}$, the time taken to
complete development of the BPSV up to the end of Phase 2, from which
point it is manufactured to be held in an investigational reserve, is:

``` math
Y^{(B)} = Y_0^{(B)} + Y_1^{(B)} + Y_2^{(B)}.
```

The upfront cost of securing the investigational reserve is

$$\begin{equation}
D_{s,y}^{\text{(BP-sec)}} = \begin{cases}
 A_4A_5
\\; & \\; s=1 \\;\\&\\;y=Y^{(B)}+1\\\\
0  \\; & \\; s\neq 1\\;\\|\\;y\neq Y^{(B)}+1
\end{cases}
\qquad(2.2)
\end{equation}$$

where $A_4 =100,000$ is the size of the reserve and $A_5 =0.113$ is the
cost per dose in USD, coming from the upfront cold-chain equipment cost
estimate of 138 million USD for 1.2 billion doses (Griffiths et al.
2021).

The cost of goods sold (COGS) is $G = 4.68$ USD per dose. Fill/finish
costs from Kis (2021) of 0.29 and 0.39 USD per dose respectively for
Moderna and Pfizer doses translate to 7.2% of COGS on average. Then the
cost of drug substance, accounting for the fill/finish margin
$M_f = 0.07$ and the profit margin $M_p = 0.2$, is
$G(1-M_f)(1+M_p) = 5.21$ USD per dose.

The reserve is replenished every $Y_{rep} = 3$ years based on the
storage characteristics for Ervebo (World Health Organization 2019).
Then the annual cost to maintain the reserve of $A_4 =100,000$ doses is

$$\begin{equation}
D_{s,y}^{\text{(BP-inv)}} = \begin{cases}
 \frac{A_4}{Y_{rep}}G  (1-M_f)(1+M_p) + A_1A_4
\\; & \\; s=1 \\;\\&\\;y>Y^{(B)}\\\\
0  \\; & \\; s\neq 1\\;\\|\\;y\leq Y^{(B)}
\end{cases}
\qquad(2.3)
\end{equation}$$

where $A_1 = 0.01$ USD is the annual reservation cost per dose, coming
from the recurring cold-chain cost estimate of 12 million USD for 1.2
billion doses (Griffiths et al. 2021).

<div class="figure">

<img src="README_files/figure-gfm/bpsvinv-1.png" alt="BPSV investigational reserve costs accumulated from the completion of Phase 2 to year 15 with uniformly distributed discount rate."  />
<p class="caption">

<span id="fig:bpsvinv"></span>Figure 2.2: BPSV investigational reserve
costs accumulated from the completion of Phase 2 to year 15 with
uniformly distributed discount rate.
</p>

</div>

<!-- Target: 1 (0.9 1 1.1) -->

## 2.3 SSV capacity reservation

<!-- **This matches the spreadsheet results.** -->

Reservation sizes, in billions, depend on scenarios. It includes the
$A_3 = 0.5$ billion doses reserved for HIC (325 million for the EU
(Pfizer 2023), and 150 million for the USA (PR Newswire 2022), rounded
up to 0.5 billion for simplicity of presentation). The cost of the EU
reservation is 160 million EUR per year (Martuscelli 2023); assuming an
exchange rate of 1.08, the cost per dose per year is $A_2 = 0.53$ USD.
We define the scenario-dependent total reservation size as:

<!-- The cost per dose reservation per year is $A_2 = 0.53$ USD. Reservation sizes, in billions, depend on scenarios, including the $A_3 = 0.5$ billion doses reserved for HIC, as follows: -->

``` math
M_{R,s} = \begin{cases}A_3 & s\in\{0, 1, 4, 7, 10\} \\ 
A_3+0.7 & s\in\{2, 5, 8\} \\ 
A_3+2 & s\in\{3, 6, 9\} \end{cases}
```

Then the total cost per year is

$$\begin{equation}
D_s^{\text{(S-cap)}} =  M_{R,s} A_2
\qquad(2.4)
\end{equation}$$

The annual costs in billion USD are 0.27, 0.64, and 1.33, respectively.

<div class="figure">

<img src="README_files/figure-gfm/capres-1.png" alt="Capacity reservation costs accumulated over 15 years with uniformly distributed discount rate."  />
<p class="caption">

<span id="fig:capres"></span>Figure 2.3: Capacity reservation costs
accumulated over 15 years with uniformly distributed discount rate.
</p>

</div>

<!-- Targets: -->

<!-- 3,086  (2,897 3,074 3,269) -->

<!-- 7,407  (6,954 7,378 7,845) -->

<!-- 15,431 (14,487 15,370  16,344) -->

## 2.4 Enabling activities

<!-- **This matches the spreadsheet results** -->

Denote the target “days to SSV” by $\zeta$, so that
$\zeta\in\lbrace 365, 200, 100 \rbrace$, which are the three variations
we consider enabling activities might achieve. We assume that
$Y^{(200)}=5$ years are required to achieve 200 days to SSV, and
$Y^{(100)}=15$ years are required to achieve 100 days to SSV. Then
annual costs, $E=700$ million USD, accumulate depending on the year and
the target:

$$\begin{equation}
D_{s,y}^{\text{(en)}} = \begin{cases}E & \zeta(s)=200 \\;\\&\\; y\leq Y^{(200)} \\; |\\; \zeta(s)=100\\; \\& \\;y\leq Y^{(100)} \\\\ 
0 & \zeta(s)=365 \\;|\\; y > Y^{(100)} \\;|\\; \zeta(s)=200 \\;\\&\\; y \\;>\\; Y^{(200)}  \end{cases}
\qquad(2.5)
\end{equation}$$

We use $\zeta(s)$ to denote the mapping from our scenario definitions to
their respective $\zeta$ values as follows:

``` math
\zeta(s) = \begin{cases} 365 & s\in\{0, 1, 2, 3, 10\} \\ 
200 & s\in\{4, 5, 6\} \\ 
100 & s\in\{7, 8, 9\} \end{cases}
```

<div class="figure">

<img src="README_files/figure-gfm/en-1.png" alt="Enabling costs accumulated over 15 years with uniformly distributed discount rate."  />
<p class="caption">

<span id="fig:en"></span>Figure 2.4: Enabling costs accumulated over 15
years with uniformly distributed discount rate.
</p>

</div>

<!-- Targets: -->

<!-- 3,242  (3,182 3,241 3,302) -->

<!-- 8,126 (7,629 8,094 8,607) -->

# 3 Response cost equation

We write total response costs as

``` math
D_{s,y}^{\text{(res)}} = \frac{1}{(1+r)^y}\left(D_{s}^{\text{(S-RD)}} + D_{s}^{\text{(BP-resRD)}} + D_{s,y}^{\text{(S-proc)}} + D_{s}^{\text{(BP-proc)}} + D_{s,y}^{\text{(S-del)}} + D_{s,y}^{\text{(BP-del)}}\right)
```

where

- $D_{s}^{\text{(S-RD)}}$ is the R&D cost for SSV; see Equation (3.1)
- $D_{s}^{\text{(BP-resRD)}}$ is the R&D cost of BPSV after an outbreak;
  see Equation (3.2)
- $D_{s,y}^{\text{(S-proc)}}$ is the cost of procuring SSV; see Equation
  (3.3)
- $D_{s}^{\text{(BP-proc)}}$ is the cost of procuring BPSV; see Equation
  (3.4)
- $D_{s,y}^{\text{(S-del)}}$ is the cost of delivering SSV; see Equation
  (3.5)
- $D_{s,y}^{\text{(BP-del)}}$ is the cost of delivering BPSV; see
  Equation (3.6)

We present computation for this cost with reference to the beginning of
the outbreak. Therefore, indices $y$ in this section do not correspond
to the same index in the previous section, where $y$ indexed years of
investment pre-pandemic.

## 3.1 Risk-adjusted R&D cost per candidate calculation

### 3.1.1 SSV

<!-- **These don't match the spreadsheet results. Values too low.** -->

Trial costs are adjusted for the duration of the trial, which depend on
the R&D enabling investment, denoted
$\zeta\in\lbrace 365, 200, 100\rbrace$:

``` math
T_{\zeta,i}^{(e)} = (1+\pi)\frac{W_i^{(\zeta)}}{52Y_{i}^{(B)}}T_i^{(e)}
```

where $\pi = 0.28$ is inflation from 2018 to 2025, $T_i^{(e)}$ is the
cost per Phase $i$ of experienced developers (i.e. we assume only
experienced manufacturers undertake reactive R&D), $Y_{i}^{(B)}$ is the
usual phase duration in normal times in years, and $W_i^{(\zeta)}$ is
its expected duration in weeks given enabling investments made prior to
the outbreak.

The probability of success of each phase comes from COVID-19 data
(Linksbridge SPC 2025):

``` math
P_i^{\text{(SSV)}} \sim \text{Beta}\left(\sum_{j=i+1}^4X_j+1, X_i + 1 \right)
```

for $i \in \lbrace 0,1,2,3 \rbrace$ where $X_i$ is the number of
candidates that failed in phase $i$ and $X_4$ the number that succeeded
to licensure.

The probabilities of phase occurrence are:

``` math
\hat{P}_i^{\text{(SSV)}} = \begin{cases}1 & i=0 \\ 
\prod_{j=0}^{i-1}P_j^{\text{(SSV)}} & i\in\lbrace 1,2,3,4\rbrace 
\end{cases}
```

Then the total cost is

$$\begin{equation}
D_s^{\text{(S-RD)}} = N^{\text{(SSV)}}\left(\sum_{i=0}^3 \hat{P}_i^{\text{(SSV)}} \cdot T_{\zeta(s),i}^{(e)} +  \hat{P}_4^{\text{(SSV)}} T_4\right)
\qquad(3.1)
\end{equation}$$

where $T_4$ is the cost of licensure. We multiply by the number of
candidates, $N^{\text{(SSV)}}$, to get the total cost from the weighted
average per candidate, where

``` math
N^{\text{(SSV)}} = n^{\text{(SSV)}} + F^{-1}_{NegBin}\left(Q^{\text{(SSV)}}; n^{\text{(SSV)}},  \hat{P}_4^{\text{(SSV)}} \right)
```

is chosen to secure at least $n^{\text{(SSV)}} = 5$ successful
candidates with probability $Q^{\text{(SSV)}} = 90$%. Here,
$F^{-1}_{NegBin}\left(q; n,  p \right)$ is the cumulative density of a
negative binomial distribution with parameters $n$ and $p$ evaluated at
quantile $q$.

<div class="figure">

<img src="README_files/figure-gfm/posssv-1.png" alt="Risk-adjusted R&amp;D cost to secure at least five successful SSV candidates"  />
<p class="caption">

<span id="fig:posssv"></span>Figure 3.1: Risk-adjusted R&D cost to
secure at least five successful SSV candidates
</p>

</div>

<!-- Targets: -->

<!-- 250 (107 170 275) -->

<!-- 153 (54 83 135) -->

<!-- 85 (27 49 88) -->

### 3.1.2 BPSV

<!-- **This is a little higher than the spreadsheet results** -->

One BPSV candidate that has passed through phases 0 to 2 prior to the
outbreak goes through Phase 3 during the response. The duration is
$W_3^{(365)}=18$ weeks. Thus we write the BPSV R&D response cost

$$\begin{equation}
D_s^{\text{(BP-resRD)}} = \begin{cases}\left( (1+\pi)\frac{W_3^{(365)}}{52Y_3^{(B)}}T_3^{(e)} + T_4\right) \\; & \\; s=1 \\\\
0  \\; & \\; s\neq 1
\end{cases}
\qquad(3.2)
\end{equation}$$

<div class="figure">

<img src="README_files/figure-gfm/bpsvresrd-1.png" alt="Reactive R&amp;D cost for BPSV"  />
<p class="caption">

<span id="fig:bpsvresrd"></span>Figure 3.2: Reactive R&D cost for BPSV
</p>

</div>

<!-- Target: 11 (2 4 8) -->

## 3.2 Procurement cost calculation

The cost per dose comes from the cost of goods sold (COGS), $G = 4.68$
USD, adjusted for a profit margin ($M_p = 0.2$) and transportation
margin ($M_t = 0.1$). The 20% profit margin is at the top of range in
U.S. Government Accountability Office (2017), and thus acts as a
conservative estimate on profit margins sought by pharmaceutical
companies. The 10% estimate for transportation from manufacturer to
country isolates the transportation cost from the process of vaccination
(Gotham et al. 2019).

$S_R = G(1+M_p)(1+M_t)$ evaluates to 6.18 USD.

This cost is used both for SSV doses procured via reserved capacity, and
all newly manufactured BPSV doses.

### 3.2.1 SSV

<!-- **These values are close, but not identical, to the spreadsheet results if I adjust for the total demand** -->

We denote $A_{x,s,y}$ to be the number of doses (in billions) produced
from channel $x$ in year $y$ and scenario $s$, where
$x\in\lbrace R,E,B \rbrace$, corresponding to reserved, existing (and
unreserved), and reactively built capacity, respectively. $A_{x,s,y}$
comes from Equation (4.1). Then the total cost, in billion USD, is:

$$\begin{equation}
D_{s,y}^{\text{(S-proc)}} = A_{R,s,y} S_R  + \sum_{x\in\lbrace E,B \rbrace}  A_{x,s,y} S_U
\qquad(3.3)
\end{equation}$$

Here, $S_R = 6.18$ is the cost per reserved dose and $S_U = 18.94$ the
cost per unreserved dose in USD.

<div class="figure">

<img src="README_files/figure-gfm/costperyear-1.png" alt="SSV procurement cost"  />
<p class="caption">

<span id="fig:costperyear"></span>Figure 3.3: SSV procurement cost
</p>

</div>

<!-- Targets: -->

<!--  BAU   $213,204    $177,135    $209,062    $247,161 -->

<!-- S01    $216,458    $180,402    $212,386    $250,435 -->

<!-- S02    $195,822    $162,791    $192,045    $226,936 -->

<!-- S03    $157,183    $130,875    $154,197    $181,966 -->

<!-- S04    $218,874    $183,133    $214,909    $252,596 -->

<!-- S05    $198,810    $166,431    $195,224    $229,363 -->

<!-- S06    $169,394    $141,909    $166,360    $195,333 -->

<!-- S07    $220,033    $184,390    $216,099    $253,673 -->

<!-- S08    $197,578    $165,656    $194,070    $227,711 -->

<!-- S09    $165,769    $139,125    $162,855    $190,932 -->

<!-- S10    $207,642    $172,542    $203,619    $240,702 -->

### 3.2.2 BPSV

<!-- **This is pretty close** -->

The cost of BPSV doses is the sum of new doses supplied, $A_{BPSV,s}$,
at the reserved-capacity cost per dose, and the doses held in the
investigational reserve, for which fill/finish, transport and profit
margin costs are due.

$$\begin{equation}
D_{s}^{\text{(BP-proc)}} = \begin{cases}
A_{BPSV,s}\cdot S_R +  A_4(M_f+M_t)(1+M_p)G\\; & \\; s=1 \\\\
0  \\; & \\; s\neq 1
\end{cases}
\qquad(3.4)
\end{equation}$$

For a world population aged 65 and over of 0.85 billion, a coverage of
80% (accounting for wastage of 10%), and a cost per dose of $S_R = 6.18$
USD (the same as for SSV via reserved capacity), the procurement cost
for BPSV is 0.01 billion USD.

<!-- Target: 3,130 (2,671 3,084 3,565) -->

## 3.3 Delivery Cost Equation

### 3.3.1 SSV

<!-- **These values are ballpark correct but too concentrated**. corrected via perfect correlation between costs. -->

For populations aged 15 and above, $N_i^{(15)}$ for income group $i$, we
write

``` math
L_i = 2\cdot \lambda\cdot N_i^{(15)} / (1-\delta)
```

as the total demand for first-schedule doses for income group
$i\in\lbrace\text{LIC, LMIC, UMIC, HIC}\rbrace$, representing two doses
each for $\lambda = 80$% of the population and $\delta = 10$% wastage.

We write the delivery cost $H_{s,i,w}$ for $h_{s,i,w}$ doses given in
week $w$ and income group $i$ as follows. There are three cost tiers,
the first of which, $V_{i; 0}$, is applied to the first 10% of $L_i$
(the “start up” cost); the second ($V_{i; 11}$) to the subsequent 20%
(the “ramp up” cost); and the third ($V_{i; 31}$) to all doses
thereafter (the “at scale” cost). The same costing schedule applies both
to the first-schedule plus booster SSV doses and the BPSV rollout.

``` math
H_{s,i,w} = 
\begin{cases}
V_{i; 0}h_{s,i,w}  & \sum_{j=1}^{w-1}h_{s,i,w}\leq \frac{1}{10}L_i \\
V_{i; 10}h_{s,i,w}  & \frac{1}{10}L_i < \sum_{j=1}^{w-1}h_{s,i,w}\leq \frac{3}{10}L_i  \\
V_{i; 30}h_{s,i,w}  & \frac{3}{10}L_i < \sum_{j=1}^{w-1}h_{s,i,w}
\end{cases}
```

Then the delivery cost in year $y$ and scenario $s$ is

$$\begin{equation}
D_{s,y}^{\text{(S-del)}} = 
\sum_{w\in y} \sum_i H_{s,i,w}
\qquad(3.5)
\end{equation}$$

<div class="figure">

<img src="README_files/figure-gfm/deliverycost-1.png" alt="SSV delivery cost"  />
<p class="caption">

<span id="fig:deliverycost"></span>Figure 3.4: SSV delivery cost
</p>

</div>

<!-- Targets: -->

<!--  BAU   $115,985    $92,999 $112,301    $134,660 -->

<!-- S01    $116,404    $93,210 $112,431    $135,476 -->

<!-- S02    $115,989    $93,194 $112,640    $134,450 -->

<!-- S03    $116,234    $93,153 $112,264    $135,306 -->

<!-- S04    $116,699    $94,120 $113,068    $134,927 -->

<!-- S05    $117,038    $94,169 $112,895    $135,891 -->

<!-- S06    $117,222    $94,111 $113,502    $136,028 -->

<!-- S07    $118,839    $95,667 $115,147    $137,742 -->

<!-- S08    $117,980    $94,897 $113,822    $136,699 -->

<!-- S09    $118,170    $95,625 $114,272    $136,928 -->

<!-- S10    $114,979    $92,120 $110,950    $133,834 -->

### 3.3.2 BPSV

<!-- **These values match the spreadsheet results. (NB: more doses are purchased and delivered than there are eligible people in the population)** -->

For the BPSV, which goes only to people aged 65 or older, with
populations $N_i^{(65)}$, coverage is reached earlier in the process, so
the cost is weighted more heavily towards start up and ramp up:

$$\begin{equation}
D_s^{\text{(BP-del)}} = 
\begin{cases}
\sum_{i}D_{\text{BPSV},i}
\\; & \\; s=1 \\\\
0  \\; & \\; s\neq 1
\end{cases}
\qquad(3.6)
\end{equation}$$

``` math
D_{\text{BPSV},i} = 
\begin{cases}
N_i^{(65)}V_{i; 0}  & N_i^{(65)}\leq \frac{1}{10}N_i^{(15)} \\
\frac{N_i^{(15)}}{10} V_{i; 0} + \left(N_i^{(65)}-\frac{N_i^{(15)}}{10} \right)V_{i; 11}  & \frac{1}{10}N_i^{(15)} < N_i^{(65)}\leq \frac{3}{10}N_i^{(15)} \\
\frac{N_i^{(15)}}{10} V_{i; 0} + \frac{2}{10}N_i^{(15)} V_{i; 11} + \left(N_i^{(65)}-\frac{3}{10}N_i^{(15)} \right)V_{i; 31} & N_i^{(65)}> \frac{3}{10} N_i^{(15)}
\end{cases}
```

The logic of this is as follows:

- The increments in cost correspond to numbers of eligible people in the
  whole population, namely those aged 15 and above.
- If the number of people eligible for the BPSV is less than 10% of the
  population aged 15 and over, then all doses cost the “start up”
  amount.
- If the number of people eligible for the BPSV is more than 10% and
  less than 30% of the 15+ population, then the cost of the first doses,
  a number equal to 10% of the 15+ population, is the “start up” amount.
  All remaining doses cost the “ramp up” amount.
- If the number of people eligible for the BPSV is more than 30% of the
  15+ population, then the cost of the first doses, a number equal to
  10% of the 15+ population, is the “start up” amount. The cost of the
  second tranche of doses, a number equal to 20% of the 15+ population,
  is the “ramp up” amount. All remaining doses cost the “at scale”
  amount.

<div class="figure">

<img src="README_files/figure-gfm/bpsvdeliverycost-1.png" alt="BPSV delivery cost"  />
<p class="caption">

<span id="fig:bpsvdeliverycost"></span>Figure 3.5: BPSV delivery cost
</p>

</div>

<!-- Target: 9,873 (7,999 9,563 11,447) -->

| Country | Country status | Study type | Financial cost per dose (USD) | Source |
|:---|----|:---|----|:---|
| WHO, Gavi, and UNICEF AMC Estimate | AMC | Top down | 1.66 | Griffiths et al. (2021) |
| UNICEF Global Estimate | All | Model | 0.73 | Oyatoye (2023) |
| DRC | LIC | Bottom up | 1.91 | Moi et al. (2024) |
| Malawi | LIC | Bottom up | 4.55 | Ruisch et al. (2025) |
| Mozambique | LIC | Bottom up | 0.5 | Namalela et al. (2025) |
| Uganda | LIC | Bottom up | 0.79 | Tumusiime et al. (2024) |
| Bangladesh | LMIC | Bottom up | 0.29 | Yesmin et al. (2024) |
| Cote d’Ivoire | LMIC | Bottom up | 0.67 | Vaughan et al. (2023) |
| Nigeria | LMIC | Bottom up | 0.84 | Noh et al. (2024) |
| Philippines | LMIC | Bottom up | 2.16 | Banks et al. (2023) |
| Vietnam | LMIC | Bottom up | 1.73 | Nguyen et al. (2024) |
| Ghana | LMIC | CVIC tool | 2.2–2.3 | Nonvignon et al. (2022) |
| Lao PDR | LMIC | CVIC tool | 0.79–0.81 | Yeung et al. (2023) |
| Kenya | LMIC | Top down | 3.29–4.28 | Orangi et al. (2022) |
| Botswana | UMIC | Mixed | 19 | Vaughan et al. (2025) |
| South Africa | UMIC | Top down | 3.84 | Edoka et al. (2024) |

<span id="tab:delcosts"></span>Table 3.1: Literature review of global
and country-specific delivery costs

![](README_files/figure-gfm/unnamed-chunk-40-1.png)<!-- -->

# 4 SSV delivery

| Category | Reserved capacity | Private response (existing capacity) | Private response (built capacity) |
|:---|----|:---|:---|
| Annual manufacturing volume | By scenario (0.5–2.5B) | 9B minus reserved volume | 6B |
| Facility transition start | 7 weeks before vaccine approval | 7 weeks before vaccine approval | 7 weeks before vaccine approval |
| Weeks to initial manufacturing | 12 | 12 (BPSV) or 30 (no BPSV) | 48 |
| Scale-up weeks to full capacity | 10 | 16 | 16 |

Manufacturing response timeline assumptions

<!-- | Weeks from transition start | 0-11 | 12-21 | 22-29 | 30-45  | 46-47 | 48-63 | 64+ | -->

<!-- |---|---|---|---|---|---|---|---| -->

<!-- | Reserved Capacity (%)  || Scaling from 0-100 | 100 | 100 | 100 | 100 | 100 |  -->

<!-- | Private Capacity (Existing; %)  || | | Scaling from 0-100 | 100 | 100 | 100 |  -->

<!-- | Private Capacity (Response; %)  | | | |  | | Scaling from 0-100 | 100 | -->

## 4.1 Timing

We assume that manufacturers will begin producing at risk once they have
confidence in vaccine approval. Thus, facility transition (the
reorganising of manufacturing facilities in preparation for SSV dose
production) begins $I_0=7$ weeks before vaccine approval, which in turn
depends on R&D investments. We have three levels in our scenarios,
corresponding to SSVs available in 100 days, 200 days, and 365 days. The
total weeks taken for vaccine approval can be written as follows:

``` math
W^{(\zeta)} = \sum_{i=0}^3 W_i^{(\zeta)}
```

for $\zeta\in\lbrace 365, 200, 100\rbrace$. These work out as 52, 28,
and 14 weeks, respectively. Thus “week 0” for manufacturing occurs 45,
21, and 7 weeks, respectively, after the new pathogen has been
sequenced. We denote this variable $w_s^{(0)}$:

``` math
w_s^{(0)} = W^{(\zeta(s))} - I_0 = \begin{cases}45 & s\in\lbrace 0, 1, 2, 3, 10\rbrace \\ 
22 & s\in\lbrace 4, 5, 6\rbrace \\ 
7 & s\in\lbrace 7, 8, 9\rbrace \end{cases}
```

## 4.2 Production

We estimate total global manufacturing potential to be $M_G=15$ billion
doses per year, and the amount currently in operation to be $M_C=9$. The
volume that is reserved, in billion doses, including the HIC-specific
reservation of $A_3=0.5$ billion doses, depends on the scenarios as
follows:

``` math
M_{R,s} = \begin{cases}A_3 & s\in\lbrace 0, 1, 4, 7, 10\rbrace \\ 
A_3 + 0.7 & s\in\lbrace 2, 5, 8\rbrace \\ 
A_3 + 2 & s\in\lbrace 3, 6, 9\rbrace \end{cases}
```

where $s=0$ denotes the BAU scenario. By definition,
$M_{E,s} = M_C - M_{R,s}$ (existing unreserved capacity (“E”) equals the
total currently existing (“C”) minus reserved capacity (“R”)), and
$M_B=M_G-M_C$ (newly built manufacturing (“B”) equals the global total
(“G”) minus the existing capacity).

Then the number of doses, in billions, that are made from capacity
$x\in \lbrace R, E, B\rbrace$ in week $w$ of scenario $s$ is:

``` math
Z_{x,s,w} = \begin{cases}0 & w-w_s^{(0)} \leq I_x \\ 
\frac{1}{52}\frac{w-w_s^{(0)}-I_x}{C_x}M_{x,s} & w-w_s^{(0)}\in(I_x, I_x+C_x] \\ 
\frac{1}{52}M_{x,s}  & w-w_s^{(0)}> I_x+C_x
\end{cases}
```

<!-- \frac{1}{52}M_{R,s}  & w\in[I_R+C_R, I_E)\\\\  -->

<!-- \frac{1}{52}\left(M_{R,s} + \frac{w-I_E+1}{C_E}M_{E,s}\right) & w\in[I_E, I_E+C_E)\\\\  -->

<!-- \frac{1}{52}\left(M_{R,s} + M_{E,s}\right)  & w\in[I_E+C_E, I_B)\\\\  -->

<!-- \frac{1}{52}\left(M_{R,s} + M_{E,s} + \frac{w-I_B+1}{C_B}M_{B}\right) & w\in[I_B, I_B+C_B)\\\\  -->

Here, $I_R = 12$ is the number of weeks to initial manufacturing for
reserved capacity, assuming streamlined technology transfer and process
set up (around 2 months) and facility process validation (around 1
month) (Kis and Rizvi 2021). $C_R = 10$ is its number of weeks to scale
up to full capacity, taking the lower end of the mRNA range assumed
readiness from reserved capacity in Vaccines Europe (2024). $I_B = 48$
is the number of weeks to initial manufacturing for newly built
capacity. This assumes early planning phase (around 2 months), longer
facility improvement to build new infrastructure (around 5 months), tech
transfer (around 2 months), and facility/process setup (around 2 months)
(Kis and Rizvi 2021). This also aligns with realistic estimate from
manufacturing stakeholder interviews (Feddema et al. 2023). $C_B = 16$
is its number of weeks to scale up to full capacity, taking the middle
of the range from Vaccines Europe (2024).

``` math
I_E = \begin{cases}
 I_{E,1} \; & \; s=1 \\
I_{E,0}  \; & \; s\neq 1
\end{cases}
```

where $I_{E,0} = 30$ and $I_{E,1} = 12$ are the number of weeks to
initial manufacturing for existing and unreserved capacity
(i.e. manufacturing conversion for SSVs is faster in the presence of
BPSVs as we assume that they are manufactured using the same platform).
In the absence of BPSV, we assume early planning phase (around 2
months), streamlined facility improvement because using existing
infrastructure (around 1 month), tech transfer (around 2 months), and
facility/process set up (around 2 months) (Kis and Rizvi 2021).
$C_E = 16$ is its number of weeks to scale up to full capacity, assumed
to be the same as $C_B$. These timelines are shown in Table
<a href="#tab:mantimeline">4.1</a>.

| Weeks from transition start | Reserved Capacity (%) | Existing Private Capacity (%) | Response Private Capacity (%) |
|:---|:---|:---|:---|
| 0–11 |  |  |  |
| 12–21 | Scales from 0 to 100 |  |  |
| 22–29 | 100 |  |  |
| 30–45 | 100 | Scales from 0 to 100 |  |
| 46–47 | 100 | 100 |  |
| 48–63 | 100 | 100 | Scales from 0 to 100 |
| 64+ | 100 | 100 | 100 |

<span id="tab:mantimeline"></span>Table 4.1: Vaccine Production Timeline
when there is no BPSV. When BPSV is also modelled, Existing Private
Capacity scales from 0 to 100 in weeks 12–21.

<div class="figure">

<img src="README_files/figure-gfm/supply-1.png" alt="Doses made available from manufacturing per scenario. Weeks are in reference to the sequencing of the pathogen."  />
<p class="caption">

<span id="fig:supply"></span>Figure 4.1: Doses made available from
manufacturing per scenario. Weeks are in reference to the sequencing of
the pathogen.
</p>

</div>

<!-- In Figure <a href="#fig:supply">4.1</a>, the following scenarios have identical supply (because they have the same capacity reservations and R\&D investments): BAU & S10. -->

## 4.3 Allocation

Denote the weekly allocated doses at week $w$ from capacity $x$ to
income level $i$ $k_{s,x,i,w}$, and the cumulative number $K_{s,i,w}$,
such that

``` math
K_{s,i,w} = \sum_{x\in\lbrace R,E,B\rbrace}\sum_{j=0}^w k_{s,x,i,j}.
```

<!-- assuming vaccine wastage of $\delta = 0.1$. -->

``` math
k_{s,R,i,w} = \begin{cases}
\left(\frac{A_3}{M_{R,s}} + \frac{M_{R,s}-A_3}{M_{R,s}}\frac{N_{HIC}}{N_T}\right)Z_{R,s,w}             & K_{s,\text{HIC},w} <  L_{\text{HIC}}\;\&\; i=\text{HIC} \\
\frac{M_{R,s}-A_3}{M_{R,s}}\frac{N_{i}}{N_T}Z_{R,s,w}                    & K_{s,\text{HIC},w} < L_{\text{HIC}}\;\&\; i\neq\text{HIC}  \\
0 & K_{s,\text{HIC},w} \geq L_{\text{HIC}} \;\&\; i=\text{HIC}\\
\frac{N_{i}}{N_{UMIC}+N_{LMIC}+N_{LIC}}Z_{R,s,w} & K_{s,\text{HIC},w} \geq L_{\text{HIC}} \;\&\;  K_{s,\text{UMIC},w} < L_{\text{UMIC}} \;\&\; i\neq\text{HIC}\\
0 & K_{s,\text{UMIC},w} \geq L_{\text{UMIC}} \;\&\; i=\text{UMIC}\\
\frac{N_{i}}{N_{LMIC}+N_{LIC}}Z_{R,s,w} & K_{s,\text{UMIC},w} \geq L_{\text{UMIC}} \;\&\;  K_{s,\text{LMIC},w} < L_{\text{LMIC}} \;\&\; i\notin  \lbrace\text{HIC},\text{UMIC}\rbrace\\
0 & K_{s,\text{LMIC},w} \geq L_{\text{LMIC}} \;\&\; i=\text{LMIC}\\
Z_{R,s,w}             & K_{s,\text{LMIC},w} \geq L_{\text{LMIC}} \;\&\; K_{s,\text{LIC},w} < L_{\text{LIC}} \;\&\; i=\text{LIC}\\
0 & K_{s,\text{LIC},w} \geq L_{\text{LIC}} 
\end{cases}
```

where $N_T = \sum_{i\in\lbrace\text{HIC,UMIC,LMIC,LIC}\rbrace}N_i$.

The logic of this reads as follows:

- $A_3=0.5$ billion doses per year from reserved capacity go exclusively
  to HIC, which is expressed as a fraction of the total reservation,
  $M_{R,s}$
- Any remaining reserved capacity doses are allocated according to
  population
- Once HIC reach their total demand, doses from reserved capacity are
  split proportional to population between UMIC, LMIC and LIC, and so on

For $x\in\lbrace E,B\rbrace$,

``` math
k_{s,x,i,w} = \begin{cases}
Z_{x,s,w}            & K_{s,\text{HIC},w} < L_{\text{HIC}} \;\&\; i=\text{HIC} \\
0                     & K_{s,\text{HIC},w} < L_{\text{HIC}} \;\&\; i\neq\text{HIC} \\
Z_{x,s,w}            & K_{s,\text{HIC},w} \geq L_{\text{HIC}} \;\&\; K_{s,\text{UMIC},w} < L_{\text{UMIC}} \;\&\; i=\text{UMIC} \\
0                     & K_{s,\text{HIC},w} \geq L_{\text{HIC}} \;\&\; K_{s,\text{UMIC},w} < L_{\text{UMIC}} \;\&\; i\neq\text{UMIC} \\
Z_{x,s,w}            & K_{s,\text{UMIC},w} \geq L_{\text{UMIC}} \;\&\; K_{s,\text{LMIC},w} < L_{\text{LMIC}} \;\&\; i=\text{LMIC} \\
0                     & K_{s,\text{UMIC},w} \geq L_{\text{UMIC}} \;\&\; K_{s,\text{LMIC},w} < L_{\text{LMIC}} \;\&\; i\neq\text{LMIC} \\
Z_{x,s,w}            & K_{s,\text{LMIC},w} \geq L_{\text{LMIC}} \;\&\; i=\text{LIC} \\
0                     & K_{s,\text{LMIC},w} \geq L_{\text{LMIC}} \;\&\; i\neq\text{LIC} 
\end{cases}
```

The logic of this reads as follows:

- Until HIC demand is reached, all doses from unreserved capacity go to
  HIC. None go to UMIC, LMIC or LIC.
- Once HIC demand has been met and until UMIC demand is reached, all
  doses from unreserved capacity go to UMIC. None go to HIC, LMIC or
  LIC.
- Once HIC and UMIC demand have been met and until LMIC demand is
  reached, all doses from unreserved capacity go to LMIC. None go to
  HIC, UMIC or LIC.
- Once HIC, UMIC and LMIC demand have been met, all remaining doses from
  unreserved capacity go to LIC. None go to LMIC, UMIC or HIC.

Total supply of first-schedule doses in each year period is

``` math
A_{x,s,y}^{(1)} = \sum_i\sum_{w\in y}k_{s,x,i,w}.
```

We assume, for every second dose of SSV, a booster will be given one
year later for $N^{\text{(boost)}} = 2$ years.

Thus

``` math
A_{s,y}^{(2)} = \begin{cases}
\frac{1}{2}\sum_{x}A_{x,s,y-1}^{(1)}            & y=2 \\
\frac{1}{2}\sum_{x}\left(A_{x,s,y-1}^{(1)} + A_{x,s,y-2}^{(1)}\right)            & y>2 
\end{cases}
```

and

``` math
A_{x,s,y}^{(2)} = \min(A_{s,y}^{(2)}, M_R - A_{R,s,y}^{(1)})
```

for $x=R$ and

``` math
A_{x,s,y}^{(2)} = \max(A_{s,y}^{(2)} - A_{R,s,y}^{(2)}, 0)
```

for $x\in\lbrace E, B \rbrace$.

Then

$$\begin{equation}
A_{x,s,y} = A_{x,s,y}^{(1)} + A_{x,s,y}^{(2)}.
\qquad(4.1)
\end{equation}$$

<div class="figure">

<img src="README_files/figure-gfm/procurement-1.png" alt="Doses procured by country income level"  />
<p class="caption">

<span id="fig:procurement"></span>Figure 4.2: Doses procured by country
income level
</p>

</div>

## 4.4 Delivery

Delivery is written as $h_{s,i,w}^{(j)}$ doses delivered in scenario
$s$, income group $i$ and week $w$ for schedule $j$, which is $j=1$ for
first-dose SSV, $j=2$ for second-dose SSV, and $j=2+k$ for
$k=\lbrace 1,...,N^{(boost)}\rbrace$. Given the delivery rate assumed in
scenario $s$ for income level $i$, there is a maximum number of doses
$\bar{h}_{s,i}$ that can be given in any week.

The second dose is prioritised over the first, and follows the first by
four weeks, so

``` math
h_{s,i,w}^{(2)} = h_{s,i,w-4}^{(1)}.
```

Available doses are $K_{s,i,w}$, the cumulative doses allocated to
income group $i$ by week $w$, minus doses given so far. First doses stop
being given once $L_i/2$ is reached.

``` math
h_{s,i,w}^{(1)} =
\max\left( 0,
\min\left(  \bar{h}_{s,i} - h_{s,i,w}^{(2)}, 
K_{s,i,w} - h_{s,i,w}^{(2)} - \sum_{j=1}^2 \sum_{k=1}^{w-1} h_{s,i,k}^{(j)},
L_i/2 - \sum_{k=1}^{w-1} h_{s,i,k}^{(1)}
\right)
\right)
```

Booster doses are given for $j=2+k$ for
$k=\lbrace 1,...,N^{(boost)}\rbrace$:

``` math
h_{s,i,w}^{(2+k)} = h_{s,i,w-52k}^{(2)}.
```

Total doses are therefore

``` math
h_{s,i,w} = \sum_{j=1}^{2+N^{(boost)}}h_{s,i,w}^{(j)}.
```

<div class="figure">

<img src="README_files/figure-gfm/scendelivery-1.png" alt="Cumulative vaccine coverage (second SSV dose) by country income level"  />
<p class="caption">

<span id="fig:scendelivery"></span>Figure 4.3: Cumulative vaccine
coverage (second SSV dose) by country income level
</p>

</div>

The input to the impact model is $h_{s,i,w}^{(2)}$, i.e. doses delivered
per week, per scenario, per income level. The weekly value is
transformed to a daily value by dividing by 7, i.e. every day in a given
week sees the same number of doses distributed. The impact model
combines LIC and LMIC into a single category, LLMIC. For this, a
population-weighted average is taken of $h_{s,\text{LIC},w}^{(2)}$ and
$h_{s,\text{LMIC},w}^{(2)}$. The same applies to BPSV delivery.

# 5 BPSV delivery

## 5.1 Timing

The duration of the Phase 3 trial is $W_3^{(365)} = 18$ weeks. The time
to manufacturing transition is $I_R = 12$ weeks, and the time to
manufacturing scale-up $C_R = 10$ weeks; these are the same as the
reserved-capacity times for SSV.

Facility transition occurs in week 1. Thus manufacturing begins in week
$1+I_R = 13$ and dose distribution begins in week $1+W_3^{(365)} = 19$.

## 5.2 Production

The number of doses, in billions, that are made in week $w$ is:

``` math
Z_w = \begin{cases}0 & w < I_R \\ 
\frac{1}{52}\frac{w-I_x+1}{C_x}M_{x,s} & w\in[I_R, I_R+C_R) \\ 
\frac{1}{52}M_{x,s}  & w-1\geq I_R+C_xR
\end{cases}
```

<div class="figure">

<img src="README_files/figure-gfm/bpsvsupply-1.png" alt="BPSV doses made available from manufacturing. Weeks are in reference to the sequencing of the pathogen."  />
<p class="caption">

<span id="fig:bpsvsupply"></span>Figure 5.1: BPSV doses made available
from manufacturing. Weeks are in reference to the sequencing of the
pathogen.
</p>

</div>

## 5.3 Allocation

Doses are all allocated in proportion to eligible populations.

<div class="figure">

<img src="README_files/figure-gfm/bpsvprocurement-1.png" alt="BPSV doses procured by country income level"  />
<p class="caption">

<span id="fig:bpsvprocurement"></span>Figure 5.2: BPSV doses procured by
country income level
</p>

</div>

## 5.4 Delivery

<div class="figure">

<img src="README_files/figure-gfm/bpsvdeliveryplot-1.png" alt="BPSV vaccine coverage by country income level"  />
<p class="caption">

<span id="fig:bpsvdeliveryplot"></span>Figure 5.3: BPSV vaccine coverage
by country income level
</p>

</div>

# 6 Parameter samples

![](README_files/figure-gfm/parsamples-1.png)<!-- -->![](README_files/figure-gfm/parsamples-2.png)<!-- -->![](README_files/figure-gfm/parsamples-3.png)<!-- -->![](README_files/figure-gfm/parsamples-4.png)<!-- -->![](README_files/figure-gfm/parsamples-5.png)<!-- -->![](README_files/figure-gfm/parsamples-6.png)<!-- -->![](README_files/figure-gfm/parsamples-7.png)<!-- -->![](README_files/figure-gfm/parsamples-8.png)<!-- -->![](README_files/figure-gfm/parsamples-9.png)<!-- -->![](README_files/figure-gfm/parsamples-10.png)<!-- -->![](README_files/figure-gfm/parsamples-11.png)<!-- -->![](README_files/figure-gfm/parsamples-12.png)<!-- -->![](README_files/figure-gfm/parsamples-13.png)<!-- -->![](README_files/figure-gfm/parsamples-14.png)<!-- -->![](README_files/figure-gfm/parsamples-15.png)<!-- -->![](README_files/figure-gfm/parsamples-16.png)<!-- -->![](README_files/figure-gfm/parsamples-17.png)<!-- -->![](README_files/figure-gfm/parsamples-18.png)<!-- -->![](README_files/figure-gfm/parsamples-19.png)<!-- -->![](README_files/figure-gfm/parsamples-20.png)<!-- -->![](README_files/figure-gfm/parsamples-21.png)<!-- -->![](README_files/figure-gfm/parsamples-22.png)<!-- -->![](README_files/figure-gfm/parsamples-23.png)<!-- -->![](README_files/figure-gfm/parsamples-24.png)<!-- -->![](README_files/figure-gfm/parsamples-25.png)<!-- -->![](README_files/figure-gfm/parsamples-26.png)<!-- -->![](README_files/figure-gfm/parsamples-27.png)<!-- -->

# 7 Contributors

Model: Peter Windus, Andy Torkelson

Data: Peter Windus, Andy Torkelson, Damian Walker

Documentation: Peter Windus, Andy Torkelson, Rob Johnson

R code: Rob Johnson

# 8 References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-Banks2023" class="csl-entry">

Banks, C, RD Estanislao, SJ De los Reyes, et al. 2023. *The Cost of
Delivering COVID-19 Vaccines in the Philippines*. ThinkWell.
<https://thinkwell.global/wp-content/uploads/2024/03/Cost-of-delivering-COVID19-vaccines-in-the-Philippines_final-report_19-Dec-2023.pdf>.

</div>

<div id="ref-CEPI2021" class="csl-entry">

CEPI. 2021. *CEPI 2022–2026 Strategy*. <a
href="https://static.cepi.net/downloads/2023-12/CEPI-2022-2026-Strategy-v3-Jan21_0.pdf"
class="uri">Https://static.cepi.net/downloads/2023-12/CEPI-2022-2026-Strategy-v3-Jan21_0.pdf</a>;
Coalition for Epidemic Preparedness Innovations.
<https://static.cepi.net/downloads/2023-12/CEPI-2022-2026-Strategy-v3-Jan21_0.pdf>.

</div>

<div id="ref-CEPI2022" class="csl-entry">

CEPI. 2022. *Delivering Pandemic Vaccines in 100 Days*. <a
href="https://static.cepi.net/downloads/2024-02/CEPI-100-Days-Report-Digital-Version_29-11-22.pdf"
class="uri">Https://static.cepi.net/downloads/2024-02/CEPI-100-Days-Report-Digital-Version_29-11-22.pdf</a>;
Coalition for Epidemic Preparedness Innovations.
<https://static.cepi.net/downloads/2024-02/CEPI-100-Days-Report-Digital-Version_29-11-22.pdf>.

</div>

<div id="ref-CEPI2026a" class="csl-entry">

CEPI. 2026. *Broadly Protective Coronavirus Vaccines*.
<a href="https://cepi.net/broadly-protective-coronavirus-vaccines"
class="uri">Https://cepi.net/broadly-protective-coronavirus-vaccines</a>.
<https://cepi.net/broadly-protective-coronavirus-vaccines>.

</div>

<div id="ref-Edoka2024" class="csl-entry">

Edoka, Ijeoma, Lineo Marie Matsela, Khumo Modiba, et al. 2024. “Costs of
the COVID-19 Vaccination Programme: Estimates from the West Rand
District of South Africa, 2021/2022.” *BMC Health Services Research* 24
(1): 857. <https://doi.org/10.1186/s12913-024-11251-1>.

</div>

<div id="ref-Feddema2023" class="csl-entry">

Feddema, Jelle J., Kenneth D. S. Fernald, Hans G. C. P. Schikan, and
Linda H. M. Van De Burgwal. 2023. “Upscaling Vaccine Manufacturing
Capacity - Key Bottlenecks and Lessons Learned.” *Vaccine* 41 (30):
4359–68. <https://doi.org/10.1016/j.vaccine.2023.05.027>.

</div>

<div id="ref-Glennerster2023" class="csl-entry">

Glennerster, Rachel, Christopher M. Snyder, and Brandon Joel Tan. 2023.
*Calculating the Costs and Benefits of Advance Preparations for Future
Pandemics*. In *IMF Economic Review*, vol. 71. Palgrave Macmillan UK.
<https://doi.org/10.1057/s41308-023-00212-z>.

</div>

<div id="ref-Gotham2019" class="csl-entry">

Gotham, Dzintars, Melissa Joy Barber, and Andrew M Hill. 2019.
“Estimation of Cost-Based Prices for Injectable Medicines in the WHO
Essential Medicines List.” *BMJ Open* 9 (9): e027780.
<https://doi.org/10.1136/bmjopen-2018-027780>.

</div>

<div id="ref-Gouglas2018" class="csl-entry">

Gouglas, Dimitrios, Tung Thanh Le, Klara Henderson, et al. 2018.
“Estimating the Cost of Vaccine Development Against Epidemic Infectious
Diseases: A Cost Minimisation Study.” *The Lancet Global Health* 6 (12):
e1386–96. <https://doi.org/10.1016/S2214-109X(18)30346-2>.

</div>

<div id="ref-Griffiths2021a" class="csl-entry">

Griffiths, Ulla, Alex Adjagba, Marcia Attaran, et al. 2021. *Costs of
Delivering COVID-19 Vaccine in 92 AMC Countries*. <a
href="https://www.who.int/publications/m/item/costs-of-delivering-covid-19-vaccine-in-92-amc-countries"
class="uri">Https://www.who.int/publications/m/item/costs-of-delivering-covid-19-vaccine-in-92-amc-countries</a>;
WHO, Gavi, UNICEF.
<https://www.who.int/publications/m/item/costs-of-delivering-covid-19-vaccine-in-92-amc-countries>.

</div>

<div id="ref-Kazaz2021" class="csl-entry">

Kazaz, Burak, Scott Webster, and Prashant Yadav. 2021. *Incentivizing
COVID-19 Vaccine Developers to Expand Manufacturing Capacity*. <a
href="https://www.cgdev.org/sites/default/files/incentivizing-covid-19-vaccine-developers-expand-manufacturing-capacity.pdf"
class="uri">Https://www.cgdev.org/sites/default/files/incentivizing-covid-19-vaccine-developers-expand-manufacturing-capacity.pdf</a>;
Center for Global Development.
<https://www.cgdev.org/sites/default/files/incentivizing-covid-19-vaccine-developers-expand-manufacturing-capacity.pdf>.

</div>

<div id="ref-Kis2021" class="csl-entry">

Kis, Zoltan. 2021. *Process-Cost Modelling for Producing 100
<span class="nocase">Million COVID-19 mRNA Vaccine Doses</span> Per Year
at Injectable Medicines Manufacturing Sites*. <a
href="https://msfaccess.org/sites/default/files/2021-09/COVID19_TechBrief_Process_cost_modelling_ENG.pdf"
class="uri">Https://msfaccess.org/sites/default/files/2021-09/COVID19_TechBrief_Process_cost_modelling_ENG.pdf</a>.
<https://msfaccess.org/sites/default/files/2021-09/COVID19_TechBrief_Process_cost_modelling_ENG.pdf>.

</div>

<div id="ref-Kis2021a" class="csl-entry">

Kis, Zoltan, and Zain Rizvi. 2021. *How to Make Enough Vaccine for the
World in One Year*. <a
href="https://www.citizen.org/article/how-to-make-enough-vaccine-for-the-world-in-one-year"
class="uri">Https://www.citizen.org/article/how-to-make-enough-vaccine-for-the-world-in-one-year</a>;
Public Citizen.
<https://www.citizen.org/article/how-to-make-enough-vaccine-for-the-world-in-one-year>.

</div>

<div id="ref-LinksbridgeSPC2025" class="csl-entry">

Linksbridge SPC. 2025. *Global Vaccine Market Model*.
<a href="https://www.linksbridge.com/casestudy-gvmm"
class="uri">Https://www.linksbridge.com/casestudy-gvmm</a>.
<https://www.linksbridge.com/casestudy-gvmm>.

</div>

<div id="ref-Lo2020" class="csl-entry">

Lo, Andrew W., Kien Wei Siah, and Chi Heem Wong. 2020. “Estimating
Probabilities of Success of Vaccine and Other Anti-Infective Therapeutic
Development Programs.” *Harvard Data Science Review*, ahead of print,
May. <https://doi.org/10.1162/99608f92.e0c150e8>.

</div>

<div id="ref-Martuscelli2023" class="csl-entry">

Martuscelli, Carlo. 2023. “EU Buys Vaccine Capacity to Prepare for Next
Pandemic.” *Politico*, June.
<https://www.politico.eu/article/eu-buys-vaccine-capacity-to-prepare-for-next-pandemic/>.

</div>

<div id="ref-Moi2024" class="csl-entry">

Moi, Flavia, Laura Boonstoppel, Rachel Archer, and Pierre Akilimali.
2024. *The Cost of Delivering COVID-19 Vaccines in the Democratic
Republic of the Congo*. ThinkWell.
<https://thinkwell.global/wp-content/uploads/2024/04/DRC-C19-costing-study-report_final.pdf>.

</div>

<div id="ref-Namalela2025" class="csl-entry">

Namalela, Tozé, Flavia Moi, Amélia Dipuve, et al. 2025. “The Cost of
Delivering COVID-19 Vaccines in Mozambique: A Bottom-up Costing Study.”
*BMC Health Services Research* 25 (1): 521.
<https://doi.org/10.1186/s12913-025-12671-3>.

</div>

<div id="ref-Nguyen2024" class="csl-entry">

Nguyen, Van Minh, Flavia Moi, Laura Boonstoppel, Hong Thi Duong, Chien
Chinh Vien, and Minh Van Hoang. 2024. “The Cost of Delivering COVID-19
Vaccines in Vietnam.” *BMC Health Services Research* 24 (1): 779.
<https://doi.org/10.1186/s12913-024-11202-w>.

</div>

<div id="ref-Noh2024" class="csl-entry">

Noh, Dave Haeyun, Roopa Darwar, Belinda V. Uba, et al. 2024. “Cost of
COVID-19 Vaccine Delivery in Nine States in Nigeria via the U.S.
Government Initiative for Global Vaccine Access.” *BMC Health Services
Research* 24 (1): 1232. <https://doi.org/10.1186/s12913-024-11645-1>.

</div>

<div id="ref-Nonvignon2022" class="csl-entry">

Nonvignon, Justice, Richmond Owusu, Brian Asare, et al. 2022.
“Estimating the Cost of COVID-19 Vaccine Deployment and Introduction in
Ghana Using the CVIC Tool.” *Vaccine* 40 (12): 1879–87.
<https://doi.org/10.1016/j.vaccine.2022.01.036>.

</div>

<div id="ref-Orangi2022" class="csl-entry">

Orangi, Stacey, Angela Kairu, Anthony Ngatia, John Ojal, and Edwine
Barasa. 2022. “Examining the Unit Costs of COVID-19 Vaccine Delivery in
Kenya.” *BMC Health Services Research* 22 (1): 439.
<https://doi.org/10.1186/s12913-022-07864-z>.

</div>

<div id="ref-Oyatoye2023" class="csl-entry">

Oyatoye, I. 2023. *Costs and Financing Gap of Delivering COVID-19
Vaccine to 133 Low- and Middle-Income Countries*. <a
href="https://immunizationeconomics.org/wp-content/uploads/2024/01/Ibironke-Oyatoye-Costs-and-financing-gap-of-C19v-delivery-in-LMICS_Final.pdf"
class="uri">Https://immunizationeconomics.org/wp-content/uploads/2024/01/Ibironke-Oyatoye-Costs-and-financing-gap-of-C19v-delivery-in-LMICS_Final.pdf</a>.
<https://immunizationeconomics.org/wp-content/uploads/2024/01/Ibironke-Oyatoye-Costs-and-financing-gap-of-C19v-delivery-in-LMICS_Final.pdf>.

</div>

<div id="ref-Pfizer2023" class="csl-entry">

Pfizer. 2023. *Pfizer and the European Commission Enter into
Manufacturing Reservation Agreement for <span class="nocase">mRNA-based
Vaccines</span> to Help Protect Against Future Pandemics*. <a
href="https://www.pfizer.com/news/announcements/pfizer-and-european-commission-enter-manufacturing-reservation-agreement-mrna"
class="uri">Https://www.pfizer.com/news/announcements/pfizer-and-european-commission-enter-manufacturing-reservation-agreement-mrna</a>.
<https://www.pfizer.com/news/announcements/pfizer-and-european-commission-enter-manufacturing-reservation-agreement-mrna>.

</div>

<div id="ref-PRNewswire2022" class="csl-entry">

PR Newswire. 2022. *Seqirus and U.S. Government Renew Multi-Year
Agreement for Influenza Pandemic Preparedness and Response*. PR
Newswire.
<https://www.prnewswire.com/news-releases/seqirus-and-us-government-renew-multi-year-agreement-for-influenza-pandemic-preparedness-and-response-301490505.html>.

</div>

<div id="ref-Ruisch2025" class="csl-entry">

Ruisch, Anika, Simon Ntopi, Ishani Mathur, et al. 2025. “The Cost of
Delivering COVID-19 Vaccines in Four Districts in Malawi.” *Cost
Effectiveness and Resource Allocation* 23 (1): 36.
<https://doi.org/10.1186/s12962-025-00610-2>.

</div>

<div id="ref-Tumusiime2024" class="csl-entry">

Tumusiime, Cathbert, Rachel Archer, Charlotte Muheki, et al. 2024. *The
Cost of Delivering COVID-19 Vaccines in Kampala, Uganda*. ThinkWell.
<https://immunizationeconomics.org/wp-content/uploads/2024/05/thinkwell-report-uganda-final.pdf>.

</div>

<div id="ref-UN2024" class="csl-entry">

UN. 2024. *World Population Prospects 2024, Online Edition*. United
Nations, Department of Economic and Social Affairs, Population Division.
<https://population.un.org/wpp/>.

</div>

<div id="ref-U.S.BLS2025" class="csl-entry">

U.S. BLS. 2025. *CPI Inflation Calculator*.
<https://www.bls.gov/data/inflation_calculator.htm>.

</div>

<div id="ref-U.S.GovernmentAccountabilityOffice2017" class="csl-entry">

U.S. Government Accountability Office. 2017. *Drug Industry: Profits,
Research and Development Spending, and Merger and Acquitisition Deals*.
<a href="https://www.gao.gov/products/gao-18-40"
class="uri">Https://www.gao.gov/products/gao-18-40</a>.
<https://www.gao.gov/products/gao-18-40>.

</div>

<div id="ref-VaccinesEurope2024" class="csl-entry">

Vaccines Europe. 2024. *Vaccines Europe Analysis of Vaccine Production
Lead Times*.
<https://www.vaccineseurope.eu/media-hub/position-papers/vaccines-europe-analysis-of-vaccine-production-lead-times-2024/>.

</div>

<div id="ref-Vaughan2025" class="csl-entry">

Vaughan, Kelsey, Onalenna T. Mokena, Goabaone Rankgoane-Pono, Moses
Keetile, and Ulla Kou Griffiths. 2025. “Costs of Delivering COVID-19
Vaccine in Botswana During the Height of the Pandemic: A Retrospective
Study.” *BMC Health Services Research* 25 (1): 405.
<https://doi.org/10.1186/s12913-025-12455-9>.

</div>

<div id="ref-Vaughan2023" class="csl-entry">

Vaughan, K, E Smith, C Schütte, F Moi, and L Boonstoppel. 2023. *The
Cost of Delivering COVID-19 Vaccines in
<span class="nocase">C<span class="nocase">ô</span>te</span> d’Ivoire*.
ThinkWell & Genesis Analytics.
<https://thinkwell.global/wp-content/uploads/2023/09/Cote-dIvoire-final-report_FINAL.pdf>.

</div>

<div id="ref-WorldHealthOrganization2019a" class="csl-entry">

World Health Organization. 2019. *Public Assessment Summary Report:
ErveboTM, Ebola Zaire Vaccine
(<span class="nocase">rVSV$\Delta$G-ZEBOV-GP</span>, Live), Merck & Co.,
Inc. USA*. World Health Organization.
<https://extranet.who.int/prequal/sites/default/files/vwa_vaccine/VPSAR_MerckErvebo_16Dec2019.pdf>.

</div>

<div id="ref-Yesmin2024" class="csl-entry">

Yesmin, Afroja, Flavia Moi, Tarek Hossain, Rachel A. Archer, Monjurul
Islam, and Laura Boonstoppel. 2024. “The Cost of COVID-19 Vaccine
Delivery in Bangladesh.” *Human Vaccines & Immunotherapeutics* 20 (1):
2411820. <https://doi.org/10.1080/21645515.2024.2411820>.

</div>

<div id="ref-Yeung2023" class="csl-entry">

Yeung, Karene Hoi Ting, Eunkyoung Kim, Wei Aun Yap, et al. 2023.
“Estimating the Delivery Costs of COVID-19 Vaccination Using the
COVID-19 Vaccine Introduction and Deployment Costing (CVIC) Tool: The
Lao People’s Democratic Republic Experience.” *BMC Medicine* 21 (1):
248. <https://doi.org/10.1186/s12916-023-02944-1>.

</div>

</div>
