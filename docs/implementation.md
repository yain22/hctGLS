# hctGLS R manuals

| Manual | Worked examples | Editable source |
|:--|:--|:--|
| [Design-weighted Borrowing GLS](hctgls-implementation.html) | Follow the [five steps of Algorithm S1](hctgls-implementation.html#implementation-steps), then [reproduce the manuscript results](hctgls-implementation.html#paper-results). | [GLS R Markdown](hctgls-implementation.Rmd) |
| [AIPW, ACW and adaptive lasso](hctgls-comparators.html) | [Explore the three comparators](hctgls-comparators.html#method-explorer) and [compare all nine manuscript fits](hctgls-comparators.html#all-methods) on one synthetic cohort. | [Comparator R Markdown](hctgls-comparators.Rmd) |

With the local package and its comparator dependencies installed, run either command from the repository root to rebuild that manual. Rendering uses rmarkdown, knitr and Pandoc.

~~~r
rmarkdown::render("docs/hctgls-implementation.Rmd")
rmarkdown::render("docs/hctgls-comparators.Rmd")
~~~
