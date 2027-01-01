# Creates data/mariokart.rda from the data mariokart of the package openintro, with the three
# variables used in the examples.
d <- as.data.frame(openintro::mariokart)
mariokart <- data.frame(price = d$total_pr, condition = factor(d$cond, c("new", "used")),
                        title = gsub("&amp;", "&", d$title, fixed = TRUE), stringsAsFactors = FALSE)
save(mariokart, file = "data/mariokart.rda", version = 2, compress = "xz")
