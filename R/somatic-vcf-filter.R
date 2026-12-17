somatic_vcf_filter_policy <- function(policy) {
  if (is.null(policy)) return(NULL)
  strict_keys(policy, c("mode", "allow"), "somatic_vcf_filter")
  scalar_text(policy$mode, "somatic_vcf_filter.mode")
  if (!policy$mode %in% c("all", "pass_only", "allowlist"))
    stop("somatic_vcf_filter.mode must be all, pass_only or allowlist")
  if (policy$mode != "allowlist") {
    if (!is.null(policy$allow)) stop("somatic_vcf_filter.allow requires mode allowlist")
    if (policy$mode == "all") return(NULL)
    return(list(mode = "pass_only"))
  }
  allow <- policy$allow
  if (is.list(allow) && is.null(names(allow))) {
    if (!all(vapply(allow, function(x) is.character(x) && length(x) == 1L, TRUE)))
      stop("somatic_vcf_filter.allow must contain FILTER tokens")
    allow <- unlist(allow, use.names = FALSE)
  }
  if (!is.character(allow) || !length(allow) || anyNA(allow) ||
      any(!grepl("^[^;[:space:]]+$", allow)) || "." %in% allow || anyDuplicated(allow))
    stop("somatic_vcf_filter.allow must contain unique FILTER tokens without a literal dot")
  list(mode = "allowlist", allow = as.list(sort(allow, method = "radix")))
}

somatic_vcf_filter_decision <- function(filter, policy) {
  if (is.null(policy)) return("ACCEPTED")
  if (filter == ".") return("UNEVALUATED")
  if (policy$mode == "pass_only" && filter == "PASS") return("ACCEPTED")
  if (policy$mode == "allowlist") {
    tokens <- stringi::stri_split_fixed(filter, ";", omit_empty = FALSE)[[1L]]
    if (all(tokens %in% policy$allow) && (length(tokens) == 1L || !"PASS" %in% tokens))
      return("ACCEPTED")
  }
  "EXCLUDED"
}
