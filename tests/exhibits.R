library(HRAlpha)
out <- tempfile("exhibits-")
p <- reproduce_paper(out)
methods4 <- c("HR", "LFL", "PY", "LFM")
stopifnot(nrow(p$size) == 18L, nrow(p$power) == 360L, nrow(p$full) == 1L,
          nrow(p$rolling) == 7L, nrow(p$windows) == 1897L,
          nrow(p$differences) == 432L, nrow(p$checks) == 7L,
          sum(p$checks$values) == 11004L, all(p$checks$passed),
          length(p$files) == 11L, all(file.size(p$files) > 0),
          identical(p$rolling$months, seq.int(60L, 120L, 10L)),
          abs(p$full$HR - 1 / 10001) < 1e-15,
          max(abs(p$rolling$HR - c(235,259,247,240,249,249,238) / (361 - p$rolling$months))) < 1e-12,
          inherits(try(reproduce_paper(out), silent = TRUE), "try-error"))
dense <- p$power[p$power$pattern == "dense" & p$power$a == 0, methods4]
sparse <- p$power[p$power$pattern == "sparse" & p$power$a == 0, methods4]
stopifnot(all(as.matrix(dense) == as.matrix(sparse)))
unlink(out, recursive = TRUE)
