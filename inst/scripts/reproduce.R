library(HRAlpha)
args <- commandArgs(trailingOnly=TRUE)
out <- if(length(args)) args[1L] else "results"
paper <- reproduce_paper(out)
stopifnot(all(paper$checks$passed))
print(paper$checks)
print(paper$full)
print(paper$rolling)
