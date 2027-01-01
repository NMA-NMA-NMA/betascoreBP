# Creates data/copper.rda from Table 2 of Gibbons and Bhaumik (2001), Technometrics, 43, 192-198:
# measurements of copper, in micrograms per litre, for the concentration 50. Each line is a
# laboratory, with its five replicates.

copper <- data.frame(
  lab = gl(7, 5),
  replicate = rep(1:5, 7),
  measurement = c(54,     51,    52,    54,    38,
                  53,     54.6,  50,    50.1,  50,
                  47.66,  45.39, 44.27, 46.91, 47.24,
                  48.14,  54.45, 51.01, 52.86, 48.72,
                  50.06,  50.35, 49.32, 49.93, 48.08,
                  48.242, 65,    45,    43,    47,
                  45.5,   44,    40,    43,    45.986))
save(copper, file = "data/copper.rda", version = 2, compress = "xz")
