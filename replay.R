# Regenerate SOX14(IHC) and DHHC9(IHC) (308 patients each) of block 'S10' of PMC13230736 with base R:
# set.seed(123), then rnorm() in one stream. Same recipe as replay.py; exits non-zero on any mismatch.
# Needs PMC13230736-ihc-scores-gca.csv in the working directory.

pub <- read.csv("PMC13230736-ihc-scores-gca.csv", encoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE)
gca <- pub$GCA

set.seed(123)
junk <- rnorm(5236)                           # positions    0-5235 (17 blocks of 308): no published column
z1 <- rnorm(308)                              # positions 5236-5543 -> SOX14(IHC)
z2 <- rnorm(308)                              # positions 5544-5851 -> DHHC9(IHC)
gen <- list()
gen[["SOX14(IHC)"]] <- 3.3415 + gca / 60 + 5 / 3 * z1
gen[["DHHC9(IHC)"]] <- 4.04 + 0.014 * gca + 1.53 * z2

ok <- 0; n <- 0
for (col in names(gen)) {
  k <- sum(round(gen[[col]]) == pub[[col]])     # printed score = round(generated)
  cat(sprintf("%s: %d of %d scores reproduced in R\n", col, k, nrow(pub)))
  ok <- ok + k; n <- n + nrow(pub)
}
cat(sprintf("\n%d of %d scores reproduced in R.\n", ok, n))
quit(status = if (ok == n) 0 else 1)
