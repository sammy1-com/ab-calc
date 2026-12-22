# ab-calc

People stop A/B tests when the number looks good; this shows how uncertain the number still is.

![ab-calc](docs/screenshot.jpg)

## Run it
```
open index.html   # or double-click it, no build step, works offline
```

Result tab: two-proportion z-test (pooled SE), 95% CI of the difference, and a Bayesian chance that B beats A (20,000 seeded Monte Carlo draws, flat prior). Sample size tab: standard two-proportion formula, two-sided.
Checked in headless Chromium: 1000/100 vs 1000/130 gives p = 0.0355, and 10% baseline, 10% relative lift, alpha 0.05, power 0.8 gives 14,751 per variant. No automated test suite.
The z-test is a fixed-sample test: peeking and stopping early inflates false positives, which is the point of this tool.

Live: https://sammy1-com.github.io/ab-calc/
