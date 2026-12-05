# hctGLS R manuals

On GitHub, open the published guides from the [Interactive materials table](../README.md#interactive-materials). In a downloaded copy of the repository, open `docs/index.html` to use the guides locally.

| Manual or comparison | What you can do | Editable source |
|:--|:--|:--|
| [RCT-only ANOVA and ANCOVA](hctgls-rct.html) | [Compare the trial estimates and 95% intervals](hctgls-rct.html#rct-explorer) before and after adjustment for baseline covariates. | [RCT-only R Markdown](hctgls-rct.Rmd) |
| [AIPW, ACW and adaptive lasso](hctgls-comparators.html) | Fit the three comparators in R on one synthetic cohort. Trace how each uses external controls and calculates its standard error, then [change the external outcomes](hctgls-comparators.html#method-explorer). | [Comparator R Markdown](hctgls-comparators.Rmd) |
| [Design-weighted Borrowing GLS (Fixed B)](hctgls-implementation.html) | Follow the [five steps of Algorithm S1](hctgls-implementation.html#implementation-steps) from the external control regression to the trial treatment contrast and its bias-calibrated 95% interval. Then [reproduce the manuscript results](hctgls-implementation.html#paper-results). | [GLS R Markdown](hctgls-implementation.Rmd) |
| [Design-weighted Borrowing GLS with Test-and-pool (TAP)](hctgls-tap.html) | Follow [Algorithm S2](hctgls-tap.html#test-and-pool) and [change the borrowing decision](hctgls-tap.html#tap-explorer) by varying the external outcomes and first-stage level. | [TAP R Markdown](hctgls-tap.Rmd) |
| [Comparison of all methods](hctgls-comparators.html#all-methods) | Compare the fits as external outcomes change, then [read the eleven estimates and 95% intervals for the first S0 trial](hctgls-comparators.html#point-estimates-95-ci). | [Comparison in the comparator R Markdown](hctgls-comparators.Rmd) |

With the local package and its comparator dependencies installed, run a command from the repository root to rebuild that manual. Rendering uses rmarkdown, knitr and Pandoc.

~~~r
rmarkdown::render("docs/hctgls-rct.Rmd")
rmarkdown::render("docs/hctgls-implementation.Rmd")
rmarkdown::render("docs/hctgls-tap.Rmd")
rmarkdown::render("docs/hctgls-comparators.Rmd")
~~~
