#' DNA methylation of newborns and nonagenarians
#'
#' Methylation at 2000 sites of the genome in blood samples of 19 newborns and
#' 19 nonagenarians, a part of the data of Heyn et al. (2012).
#'
#' The sites are a random sample of the sites of the array without missing
#' values, to which the sites \code{cg05995465} and \code{cg06027620} have
#' been added. At the first one a few newborns are separated from the rest,
#' and at the second one the dispersion of the nonagenarians is larger. The
#' proportions are rounded to four decimal places, and they are usually
#' analysed in the scale \code{log2(b / (1 - b))}.
#'
#' @format A list with two components.
#' \describe{
#'   \item{\code{b}}{A numeric matrix with 2000 rows, the sites, named by the
#'     probe of the Illumina HumanMethylation450 array, and 38 columns, the
#'     samples of mononuclear cells, named by their accession number. Each
#'     value is the proportion of copies in which the site is methylated.}
#'   \item{\code{group}}{A factor with the group of each sample,
#'     \code{"Newborns"} or \code{"Nonagenarians"}.}
#' }
#'
#' @source Gene Expression Omnibus, accession number GSE30870,
#'   \url{https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30870}.
#'
#' @references
#' Heyn, H., Li, N., Ferreira, H. J. et al. (2012). Distinct DNA methylomes of
#' newborns and centenarians. \emph{Proceedings of the National Academy of
#' Sciences of the United States of America}, 109, 10522-10527.
#'
#' @examples
#' M <- log2(methylation$b / (1 - methylation$b))
#' boxplot(M["cg06027620", ] ~ methylation$group, xlab = "", ylab = "cg06027620")
#' set.seed(1)
#' bsvartest(M["cg06027620", ], methylation$group)
#' bsvartest(M["cg05995465", ], methylation$group)
#' bsvartest(M["cg05995465", ], methylation$group, beta = 0)
"methylation"

#' Line widths in the fabrication of integrated circuits
#'
#' Line widths after the etching, in micrometres, of 165 chips in the 18 runs
#' of the experiment of Phadke, Kackar, Speeney and Grieco (1983).
#'
#' Each run is a combination of levels of nine factors of the process of
#' forming contact windows, chosen with the orthogonal array
#' \eqn{L_{18}}{L18}. Two wafers were made in each run and the line width was
#' measured at five chips of each wafer. One wafer of run 5 broke and runs 15
#' and 18 had a single wafer.
#'
#' The value 1.22 of run 16 was pointed out as an outlier by McCullagh and
#' Pregibon (1987), and Boos and Brownie (1989) compared several tests of
#' homogeneity of the variances of the runs with and without it. Both
#' analyses use the data as printed in Table III of the source, which are the
#' ones given here. The means and the standard deviations of Table IX of the
#' source, on which its own analysis is based, do not agree with them in runs
#' 6, 7, 10, 16 and 18, and for run 16 they are the ones obtained with 2.22
#' in the place of 1.22.
#'
#' @format A data frame with 165 rows and 12 variables.
#' \describe{
#'   \item{\code{width}}{Line width, in micrometres.}
#'   \item{\code{run}}{A factor with the run, from 1 to 18.}
#'   \item{\code{wafer}}{Wafer within the run, 1 or 2.}
#'   \item{\code{position}}{A factor with the position of the chip in the
#'     wafer, \code{"top"}, \code{"center"}, \code{"bottom"}, \code{"left"} or
#'     \code{"right"}.}
#'   \item{\code{A}, \code{BD}, \code{C}, \code{E}, \code{F}, \code{G},
#'     \code{H}, \code{I}}{Levels in the run of the factors of the orthogonal
#'     array: mask dimension, viscosity and bake temperature, spin speed, bake
#'     time, aperture, exposure time, developing time and etch time.}
#' }
#'
#' @source Phadke, M. S., Kackar, R. N., Speeney, D. V. and Grieco, M. J.
#'   (1983). Off-line quality control in integrated circuit fabrication using
#'   experimental design. \emph{The Bell System Technical Journal}, 62,
#'   1273-1309. Tables II and III.
#'
#' @references
#' Boos, D. D. and Brownie, C. (1989). Bootstrap methods for testing
#' homogeneity of variances. \emph{Technometrics}, 31, 69-82.
#'
#' McCullagh, P. and Pregibon, D. (1987). k-statistics and dispersion effects
#' in regression. \emph{The Annals of Statistics}, 15, 202-219.
#'
#' @examples
#' boxplot(width ~ run, data = linewidth, xlab = "Run", ylab = "Line width")
#' without <- subset(linewidth, !(run == 16 & width == 1.22))
#' # classical tests, with and without the outlying value
#' bsvartest(width ~ run, data = linewidth, beta = 0)$p.values
#' bsvartest(width ~ run, data = without, beta = 0)$p.values
#' # beta = 0.3
#' set.seed(1)
#' bsvartest(width ~ run, data = linewidth)$p.values
#' bsvartest(width ~ run, data = without)$p.values
"linewidth"

#' Survival times of cancer patients by organ
#'
#' Survival times, in days, of 64 cancer patients according to the affected
#' organ, from the study of Cameron and Pauling (1978) on supplemental
#' ascorbate, as given by Boos, Duan and Liu (2023).
#'
#' The times are skewed to the right and their dispersion differs between the
#' organs. Boos, Duan and Liu (2023) use them to compare the scales of the
#' groups, and with the logarithms of the times the homogeneity is not
#' rejected.
#'
#' @format A data frame with 64 rows and 2 variables.
#' \describe{
#'   \item{\code{days}}{Survival time, in days.}
#'   \item{\code{organ}}{A factor with the organ, \code{"stomach"},
#'     \code{"bronchus"}, \code{"colon"}, \code{"ovary"} or \code{"breast"}.}
#' }
#'
#' @source Boos, D. D., Duan, K. and Liu, X. (2023). Pairwise comparisons for
#'   Levene-style variability parameters. \emph{Communications in Statistics -
#'   Simulation and Computation}, 52, 1562-1576. Section 6.
#'
#' @references
#' Cameron, E. and Pauling, L. (1978). Supplemental ascorbate in the
#' supportive treatment of cancer: reevaluation of prolongation of survival
#' times in terminal human cancer. \emph{Proceedings of the National Academy
#' of Sciences of the United States of America}, 75, 4538-4542.
#'
#' @examples
#' boxplot(days ~ organ, data = cancersurv, xlab = "", ylab = "Days")
#' set.seed(1)
#' bsvartest(days ~ organ, data = cancersurv, beta = 0)
#' bsvartest(days ~ organ, data = cancersurv)
#' bsvartest(log(days) ~ organ, data = cancersurv)
"cancersurv"

#' Growth of 61 countries from 1960 to 1985
#'
#' Growth of the gross domestic product per worker of 61 countries from 1960
#' to 1985 and four explanatory variables, the data of the growth study of
#' De Long and Summers (1991).
#'
#' Zaman, Rousseeuw and Orhan (2001) analysed these data with robust
#' regression, and they are an example of the documentation of the ROBUSTREG
#' procedure of SAS. In the least squares regression of \code{GDP} on the
#' four explanatory variables the nonequipment investment is not significant
#' at the 5\% level, and it is significant when Zambia, an outlier in the
#' response, is not included.
#'
#' @format A data frame with 61 rows and 6 variables.
#' \describe{
#'   \item{\code{country}}{Name of the country, abbreviated to eight
#'     characters.}
#'   \item{\code{GDP}}{Growth of the gross domestic product per worker.}
#'   \item{\code{LFG}}{Labor force growth.}
#'   \item{\code{GAP}}{Relative gap of the gross domestic product.}
#'   \item{\code{EQP}}{Equipment investment.}
#'   \item{\code{NEQ}}{Nonequipment investment.}
#' }
#'
#' @source De Long, J. B. and Summers, L. H. (1991). Equipment investment and
#'   economic growth. \emph{The Quarterly Journal of Economics}, 106, 445-502.
#'
#' @references
#' Zaman, A., Rousseeuw, P. J. and Orhan, M. (2001). Econometric applications
#' of high-breakdown robust regression techniques. \emph{Economics Letters},
#' 71, 1-8.
#'
#' @examples
#' summary(lm(GDP ~ LFG + GAP + EQP + NEQ, data = growth))$coefficients
#' tt <- bscoeftest(GDP ~ LFG + GAP + EQP + NEQ, ~ LFG + GAP + EQP, data = growth)
#' tt
#' growth$country[tt$weights < 0.5]
"growth"

#' Prices of a video game in auctions
#'
#' Total prices of 143 auctions of the video game Mario Kart for the Nintendo
#' Wii, in eBay in October 2009, and condition of the game, new or used.
#'
#' Two used games have outlying prices, 326.51 and 118.50 dollars, and their
#' titles show that other items were included in the auction. With the two
#' auctions the classical \eqn{F} test does not reject the equality of the
#' mean prices of the new and used games, and without them it does.
#'
#' @format A data frame with 143 rows and 3 variables.
#' \describe{
#'   \item{\code{price}}{Total price, in US dollars: the one of the auction
#'     plus the shipping.}
#'   \item{\code{condition}}{Condition of the game, \code{new} or \code{used}.}
#'   \item{\code{title}}{Title of the auction. One of them is missing.}
#' }
#'
#' @source Data \code{mariokart} of the package \pkg{openintro} (Diez, Barr and
#'   Cetinkaya-Rundel), from which three variables have been taken.
#'
#' @examples
#' boxplot(price ~ condition, data = mariokart, ylab = "Price")
#' without <- subset(mariokart, price < 100)
#' # equality of the variances
#' set.seed(1)
#' bsvartest(price ~ condition, data = mariokart)$p.values
#' bsvartest(price ~ condition, data = without)$p.values
#' # equality of the means: classical test, with and without the two auctions
#' bscoeftest(price ~ condition, data = mariokart, beta = 0)$p.value
#' bscoeftest(price ~ condition, data = without, beta = 0)$p.value
#' # beta = 0.22
#' bscoeftest(price ~ condition, data = mariokart)$p.value
#' bscoeftest(price ~ condition, data = without)$p.value
"mariokart"

#' Measurements of copper in seven laboratories
#'
#' Measurements of the same concentration of copper in water, 50 micrograms per
#' litre, with five replicates in each of seven laboratories.
#'
#' The data are part of a blind study with samples prepared by an independent
#' source. Two of the 35 measurements are outliers, 38 in the laboratory 1 and
#' 65 in the laboratory 6. With them the classical \eqn{F} test does not reject
#' the equality of the means of the laboratories at the 5\% level, and without
#' them it does.
#'
#' @format A data frame with 35 rows and 3 variables.
#' \describe{
#'   \item{\code{lab}}{Laboratory, a factor with levels 1 to 7.}
#'   \item{\code{replicate}}{Number of the replicate, from 1 to 5.}
#'   \item{\code{measurement}}{Measured concentration, in micrograms per litre.}
#' }
#'
#' @source Gibbons, R. D. and Bhaumik, D. K. (2001). Weighted random-effects
#'   regression models with application to interlaboratory calibration.
#'   \emph{Technometrics}, 43, 192-198, Table 2.
#'
#' @examples
#' stripchart(measurement ~ lab, data = copper, vertical = TRUE, pch = 1,
#'            xlab = "Laboratory", ylab = "Copper")
#' # equality of the variances
#' set.seed(1)
#' bsvartest(measurement ~ lab, data = copper)$p.values
#' # equality of the means: classical test, with and without the two outliers
#' without <- subset(copper, !(measurement %in% c(38, 65)))
#' bscoeftest(measurement ~ lab, data = copper, beta = 0)$p.value
#' bscoeftest(measurement ~ lab, data = without, beta = 0)$p.value
#' # beta = 0.22
#' tc <- bscoeftest(measurement ~ lab, data = copper)
#' tc$p.value
#' bscoeftest(measurement ~ lab, data = without)$p.value
#' copper[order(tc$weights)[1:2], ]
"copper"
