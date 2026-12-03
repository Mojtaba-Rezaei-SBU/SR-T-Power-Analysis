# Runtime validation report
Generated: 2026-12-03 16:37:50 +0330
Mode: FINAL (may be partial)
Data sets completed: 78000 / 78000
Method rows: 157000
Scenarios fully completed: 31 / 31
- Startup package and lmerTest smoke check: passed (see preflight_fit.csv).
- Checkpoint keys, same retained sample, rejection rule, adjusted-t df, t-tail p-values and CI coverage arithmetic: validated.
- Paired maximum condition coefficient differences within 1e-07 : TRUE
- Singular fits are retained if converged with valid inference; failures count as non-rejections. Conditional rates also reported.
- Wilson intervals and MCSE quantify simulation uncertainty, not uncertainty in the assumed effect or dropout.
- Main criteria: absolute Type I deviation <= .01; Wilson upper <= .065; power target .80; lower Wilson bound preferred; success rate >= .99 is a diagnostic gate.
- Sensitivity H0 with random slopes tests the population mean effect of zero, not zero effect for every dyad.
Decision: Central 62-dyad scenario meets prespecified power and Type I criteria, conditional on assumptions.
- No claim is made about linguistic/neural endpoints or empirical validity of dz=.41.
- Compare sensitivity results separately; this is not independent human statistical review.
