#' robust_glmm (Robust standard errors for glmer/merMod objects)
#'
#' Compute robust standard errors for generalized linear mixed models.
#'
#' @param model The glmer model object.
#'
#' @return Outputs a data.frame of results comparing model-based standard errors compared to robust standard errors. diag signifies how much larger the robust vs MBSE is.
#'
#' @examples
#' \dontrun{
#' library(lme4)
#' data(suspend, package = 'MLMusingR')
#' m1 <- glmer(sus ~ gpa + frpmp + male + (1|school), data = suspend, family = binomial)
#' robust_glmm(m1)
#' }
#'
#' @importFrom sandwich sandwich
#' @importFrom lme4 fixef
#' @importFrom stats pnorm symnum vcov
#' @export
robust_glmm <- function(model) {
  if (!requireNamespace("merDeriv", quietly = TRUE)) {
    stop(
      "Package 'merDeriv' is required for robust_glmm(). ",
      "Install it with install.packages('merDeriv').",
      call. = FALSE
    )
  }

  # Save lme4's merMod methods using utils::getS3method()
  lme4_vcov <- utils::getS3method("vcov", "merMod", envir = asNamespace("lme4"))
  lme4_summary <- utils::getS3method("summary", "merMod", envir = asNamespace("lme4"))

  # Restore lme4's vcov.merMod on exit so later summary() calls stay fast
  on.exit({
    registerS3method(
      "vcov", "lmerMod",
      lme4_vcov,
      envir = asNamespace("stats")
    )
  }, add = TRUE)

  V <- sandwich::sandwich(model)
  p <- length(lme4::fixef(model))
  Vfx <- as.matrix(V)[1:p, 1:p, drop = FALSE]   # fixed-effect block

  # Call lme4's summary.merMod directly to bypass merDeriv's vcov.lmerMod
  tmp <- lme4_summary(model)$coef
  est <- tmp[, 1]
  se <- sqrt(diag(Vfx))

  z <- est / se
  p_val <- 2 * stats::pnorm(-abs(z))
  mbse <- tmp[, 2]

  stars <- stats::symnum(
    p_val,
    corr = FALSE,
    na = FALSE,
    cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
    symbols = c("***", "**", "*", ".", " ")
  )

  data.frame(
    Estimate    = est,
    MBSE        = mbse,
    `Robust SE` = se,
    `z value`   = z,
    `Pr(>|z|)`  = p_val,
    ` `         = as.character(stars),
    diag        = se / mbse,
    check.names = FALSE
  )
}
