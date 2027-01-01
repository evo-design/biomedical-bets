# Rubric: open reading

You are reading survival results as printed in clinical trial registry records. Each packet (a text file) holds the
survival-type outcome tables of one record. Read each packet in full and find every figure that is impossible or
inconsistent as printed: rates, medians, confidence intervals, hazard ratios, units, row labels, denominators, and
comparisons between measures of the same record. Most records contain no such figure; report only figures you judge
(a) or (b) under the categories below, after checking the arithmetic and looking for documentation that explains
them.

Rules:
- Use only what the packet prints.
- Read every packet completely before you decide on it.

## Facts you may use

Each fact holds for an ordinary Kaplan–Meier (KM) estimate from one cohort of N participants with right censoring,
or for a Cox model, unless the record says otherwise.

1. Range. A KM survival estimate is 0, 1 (0% or 100%), or lies between 1/N and (N − 1)/N (100/N to 100(N − 1)/N
   percent).
2. Attainable values. Every KM estimate is a product of factors (r − 1)/r over distinct r in {2, ..., N}; ties and
   censoring add no other values. Every crude proportion k/N is among them. For example, for N = 3 the values are 1,
   2/3, 1/2, 1/3, and 0. You can list them (in percent, here for N = 7) with:
```
python3 -c "from fractions import Fraction as F; n=7; s={F(1)}
for r in range(2,n+1): s|={x*F(r-1,r) for x in s}
print(sorted(round(100*float(x),3) for x in s))"
```
3. Rounding. A printed value with d decimals stands for an interval of half a unit of its last decimal on each side
   (allow truncation too: v − t to v + 2t, with t half a unit). A cell printed with padded zeros, such as
   53.0 (7.0, 86.0), may be integers.
4. Monotonicity. Within one group and one analysis, a KM curve never rises over time.
5. Intervals. An estimate lies inside its own confidence interval, and the lower limit does not exceed the upper.
   The same holds for medians and hazard ratios.
6. Greenwood floor. The standard error (SE) of a KM estimate S from N participants is at least sqrt(S(1 − S)/N),
   whatever the censoring. Standard interval types are plain (S ± z·SE), log, log–log, logit, and arcsine square
   root; an interval narrower than any of them allows at that SE is impossible for that N. To test an interval
   (fractions, 95%, z = 1.96), compute the widest SE it allows:
```
python3 -c "import math; lo,hi,S=0.62,0.70,0.66; z=1.959964
g={'plain':(lambda s:s,lambda s:1),'log':(math.log,lambda s:1/s),
   'loglog':(lambda s:math.log(-math.log(s)),lambda s:1/(s*abs(math.log(s)))),
   'logit':(lambda s:math.log(s/(1-s)),lambda s:1/(s*(1-s))),
   'asin':(lambda s:math.asin(math.sqrt(s)),lambda s:1/(2*math.sqrt(s*(1-s))))}
print(max(abs(f(hi)-f(lo))/(2*z)/d(S) for f,d in g.values()))"
```
   and compare it with sqrt(S(1 − S)/N) (widen the limits and S by their rounding first; small margins are not
   enough to call a figure impossible).
7. Cox hazard ratios. For two groups with N1 + N0 participants and D events, any Cox model gives
   SE(log HR) >= 2/sqrt(D) >= 2/sqrt(N1 + N0). A two-sided 95% interval (L, U) therefore needs
   ln(U/L) >= 2 × 1.96 × 2/sqrt(N1 + N0).
8. Units. Under a percentage unit, values and limits that are all at most 1 (with values strictly between 0 and 1)
   are proportions printed as percentages; under a proportion or probability unit, a value above 1 is a
   percentage printed as a proportion.
9. A percentage printed with its count and denominator must equal 100k/n within rounding.
10. Two different endpoints of one group (for example overall and progression-free survival), or two groups of
    different sizes, rarely have identical estimates and limits at several time points.
11. For one group and endpoint, a median before a landmark time goes with a landmark rate of at most 50%, a median
    after it with a rate of at least 50%, and a median not reached with rates above 50%; separate measures can
    come from separate data cutoffs or populations.
12. A progression-free figure above the overall survival figure of the same group can occur for KM estimates with
    censoring; on its own it is not an error.

## Categories

- (a) impossible as printed: under the record's own labels, the figure cannot be true for an ordinary KM or Cox
  analysis of the printed groups, or it contradicts another figure of the record that must agree with it (same
  group, endpoint, analysis, and time point), or the unit or scale cannot be right.
- (b) inconsistent: possible only if the analysis behind it differs from what the record prints, and the record
  does not document that difference. Give b_type "N" when the analyzed group must differ from the printed N, and
  b_type "analysis" for another undocumented difference (cutoff, endpoint, group, or analysis). An unexplained copy
  of cells between endpoints or groups is (b, analysis) unless it contradicts a figure that must agree with it,
  which makes it (a).
- (c) explained or possible: the figure is possible as printed (the arithmetic does not rule it out once rounding
  is allowed, or there is a legitimate reason such as censoring), or the record documents what makes it possible:
  another estimator (cumulative incidence, competing risks, crude proportion of participants with an event, a
  model-based, Bayesian, or weighted estimate, a count), a subset N for the figure (participants at risk,
  evaluable, or with data at the time point; a row N), a different documented population (for example intention
  to treat or all randomized) whose size fits, a documented placeholder, or a documented unit or interval type
  that fits.

Judge a figure under what the record says it is. If a measure is a crude percentage of participants rather than a
KM estimate, the value must still be a multiple of 1/N within rounding.

## Output

Write a file with one JSON object per line, one line per packet, in packet order:
{"packet": "<packet ID>", "figures": [ {"om": <outcome measure number>, "group": "<group ID such as OG001, or ''>",
  "row": "<row and category label as printed, or ''>", "value": "<printed value with its limits, and the other
  cells involved if the problem is a comparison>", "category": "a" | "b", "b_type": "N" | "analysis" | null,
  "reason": "<at most 40 words>", "evidence": "<the printed text or values you relied on>"} ]}
Use "figures": [] for a packet with nothing to report. Every packet must have exactly one line.
