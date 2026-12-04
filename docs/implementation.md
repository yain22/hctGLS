# hctGLS implementation

Read the [implementation guide](hctgls-implementation.html) or its [editable R Markdown source](hctgls-implementation.Rmd). The guide covers the external regression, trial covariance, borrowing allowance, fixed-linear intervals, a worked example and the paper tables.

To rebuild the HTML with the local package installed, run this R command from the repository root. Rendering uses rmarkdown, knitr and Pandoc.

~~~r
rmarkdown::render("docs/hctgls-implementation.Rmd")
~~~
