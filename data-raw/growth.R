# Growth data of De Long and Summers (1991), 61 countries, 1960-1985.
# The values are those of the data set gdpgrowth of the R package regbook
# (https://github.com/ssustat/regbook, GPL >= 2), file data-raw/gdpgrowth.rda.
load("data-raw/gdpgrowth.rda")
growth <- data.frame(country = rownames(gdpgrowth), GDP = gdpgrowth$gdp, LFG = gdpgrowth$lfg,
                     GAP = gdpgrowth$gap, EQP = gdpgrowth$eqp, NEQ = gdpgrowth$neq,
                     stringsAsFactors = FALSE)
stopifnot(nrow(growth) == 61, !anyNA(growth))
# The least squares fit agrees with the one of De Long and Summers (1991)
stopifnot(all.equal(unname(round(coef(lm(GDP ~ LFG + GAP + EQP + NEQ, data = growth)), 4)),
                    c(-0.0143, -0.0298, 0.0203, 0.2654, 0.0624)))
save(growth, file = "data/growth.rda", compress = "xz", version = 2)
