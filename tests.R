source("functions.R")
test_map <- c(SRSF5 = "SFRS5", SEPT1 = "Septin 1")
result <- rename_genes(c("SRSF5", "GBP5", "SEPT1"), test_map)
stopifnot(identical(result, c("SFRS5", "GBP5", "Septin 1")))
stopifnot(auc_manual(c(3, 4), c(1, 2)) == 1)
stopifnot(auc_manual(c(1, 2), c(3, 4)) == 0)
stopifnot(auc_manual(c(1, 2), c(1, 2)) == 0.5)
set.seed(1)
a <- rnorm(20, mean = 1)
b <- rnorm(30, mean = 0)
w <- wilcox.test(a, b)$statistic
stopifnot(all.equal(auc_manual(a, b), unname(w) / (20 * 30)))

# score_updown must reproduce the Sweeney formula
toy <- matrix(c(1, 2, 3,
                4, 5, 6,
                1, 1, 1), nrow = 3, byrow = TRUE,
              dimnames = list(c("GBP5", "DUSP3", "KLF2"), c("s1", "s2", "s3")))
expected <- (toy["GBP5", ] + toy["DUSP3", ]) / 2 - toy["KLF2", ]
stopifnot(all.equal(score_updown(toy, c("GBP5", "DUSP3"), "KLF2"), expected))

# log2_cpm on a toy matrix with known answer
toy_counts <- matrix(c(10, 30,
                       90, 70), nrow = 2, byrow = TRUE)
# each column sums to 100 -> CPM = count * 10000
expected_cpm <- log2(toy_counts * 1e4 + 1)
stopifnot(all.equal(log2_cpm(toy_counts), expected_cpm))
cat("All tests passed\n")
