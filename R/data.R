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
