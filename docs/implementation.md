# hctGLS implementation

Read the [implementation guide](hctgls-implementation.html) or open its [editable R Markdown](hctgls-implementation.Rmd). The [GLS calculation](hctgls-implementation.html#implementation-steps) derives the estimate and its interval. The [shared cohort](hctgls-implementation.html#shared-cohort) and [comparator examples](hctgls-implementation.html#comparators) fit all nine manuscript columns and explain the returned diagnostics. The [replication instructions](hctgls-implementation.html#paper-results) cover the simulation tables and clinical results.

To rebuild the HTML with the local package installed, run this R command from the repository root. Rendering uses rmarkdown, knitr and Pandoc.

~~~r
rmarkdown::render("docs/hctgls-implementation.Rmd")
~~~
