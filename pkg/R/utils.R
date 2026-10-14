# Small helpers shared by both designs. Lifted verbatim from the apps.

clamp01 <- function(x) max(0, min(1, x))

opposite_relation <- function(rel) {
  if (identical(rel, "\u2264")) return("\u2265")
  if (identical(rel, "\u2265")) return("\u2264")
  "\u2265"
}

# Like %||% but also replaces NA and non-finite values with a default.
safe_num <- function(x, default) {
  if (is.null(x) || length(x) != 1L || is.na(x) || !is.finite(x)) default else x
}

shift_ref_by_wiggle <- function(ref, relation, offset) {
  if (identical(relation, "\u2264")) return(clamp01(ref - offset))
  if (identical(relation, "\u2265")) return(clamp01(ref + offset))
  clamp01(ref)
}

clamp11 <- function(x) max(-1, min(1, x))

# Base R gained %||% in 4.4.0; the apps rely on it. Defined here so the package
# also works on R >= 4.1.
`%||%` <- function(x, y) if (is.null(x)) y else x

# Relation symbols used internally (built at load time so the source stays ASCII).
.LE <- intToUtf8(0x2264)
.GE <- intToUtf8(0x2265)

# Combine the powers of the first k tests (independent data per prediction):
# "all": all tests significant (conjunction) = product of the powers;
# "any": at least one test significant (disjunction) = 1 - product of the miss probabilities.
combine_powers <- function(powers, rule = "all") {
  if (identical(rule, "any")) 1 - prod(1 - powers) else prod(powers)
}
