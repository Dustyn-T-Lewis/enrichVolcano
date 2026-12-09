cairo_works <- function() {
  before <- grDevices::dev.cur()
  suppressWarnings(grDevices::cairo_pdf(withr::local_tempfile(fileext = ".pdf")))
  opened <- !identical(grDevices::dev.cur(), before)
  if (opened) grDevices::dev.off()
  opened
}
