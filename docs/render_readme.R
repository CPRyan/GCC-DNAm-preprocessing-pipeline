# Builds README.html and README.pdf from README.md.
# Run it from the folder of the repository (the one with README.md):   Rscript docs/render_readme.R
#
# These settings used to be a YAML block at the top of README.md. GitHub shows such a block as a table above the
# text, so they are here now. Needs the R package rmarkdown and pandoc. The PDF also needs LaTeX (pdflatex): without
# it only README.html is made, and the script says how to install LaTeX.

stopifnot(file.exists("README.md"), file.exists("docs/readme_header.tex"))

title <- "GCC DNAm Preprocessing Pipeline"

# the web page
rmarkdown::render("README.md",
                  output_format = rmarkdown::html_document(pandoc_args = c("--metadata", paste0("pagetitle=", title))),
                  output_file = "README.html")

# the PDF; docs/readme_header.tex lets the long lines of code break
has_latex <- nzchar(Sys.which("pdflatex")) ||
  (requireNamespace("tinytex", quietly = TRUE) && tinytex::is_tinytex())
if (has_latex) {
  made <- tryCatch({
    rmarkdown::render("README.md",
                      output_format = rmarkdown::pdf_document(includes = rmarkdown::includes(in_header = "docs/readme_header.tex")),
                      output_file = "README.pdf")
    TRUE
  }, error = function(e) {
    message("README.pdf was not made: ", conditionMessage(e))
    FALSE
  })
  if (!made) unlink(c("README.tex", "README.log"))   # what a failed LaTeX run leaves behind
} else {
  message("README.pdf was not made: LaTeX (pdflatex) was not found.\n",
          "To install it, run in R:  install.packages(\"tinytex\"); tinytex::install_tinytex()\n",
          "then open a new terminal and run this script again.")
}
