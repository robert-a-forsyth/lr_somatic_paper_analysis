# make_figure6.R
# Combines four phased methylation locus SVGs (TERT and FAM50B) into a labelled
# vertical figure by assembling SVG XML directly with xml2. No rasterisation at any step.
# Output: SVG + PDF (via rsvg).
#
# Run from inside Fig6/ after make_figure6_methylation.sh has produced the SVGs:
#   Rscript make_figure6.R

suppressPackageStartupMessages({
  library(xml2)
})

# rsvg_pdf() is used when the rsvg package is installed (as in Fig5). The R package
# needs librsvg/glib development headers, which are not present on this system, so
# fall back to the rsvg-convert binary when it is missing. Override with RSVG_CONVERT.
svg_to_pdf <- function(svg, pdf) {
  if (requireNamespace("rsvg", quietly = TRUE)) {
    rsvg::rsvg_pdf(svg, pdf)
    return(invisible(TRUE))
  }
  bin <- Sys.getenv(
    "RSVG_CONVERT",
    "/staging/leuven/stg_00096/home/rforsyth/miniconda3/envs/severus/bin/rsvg-convert"
  )
  if (!nzchar(Sys.which(bin)) && !file.exists(bin)) {
    stop("neither the rsvg R package nor rsvg-convert is available; ",
         "set RSVG_CONVERT to an rsvg-convert binary", call. = FALSE)
  }
  status <- system2(bin, c("-f", "pdf", "-o", shQuote(pdf), shQuote(svg)))
  if (status != 0) stop("rsvg-convert failed (status ", status, ")", call. = FALSE)
  invisible(TRUE)
}

# ── Input SVGs (produced by make_figure6_methylation.sh) ─────────────────────
# Two lettered panels, each holding the 5mC and 6mA plots for one locus.
PANELS <- list(
  list(
    label = "A",
    title = "FAM50B \u2014 CCS15 PacBio Methylation",
    svgs  = c("CCS15-PB_FAM50B_5mC_CG_locus_phased.svg",
              "CCS15-PB_FAM50B_6mA_A_locus_phased.svg"),
    subs  = c("5mC", "6mA")
  ),
  list(
    label = "B",
    title = "TERT \u2014 CCS15 PacBio Methylation",
    svgs  = c("CCS15-PB_TERT_5mC_CG_locus_phased.svg",
              "CCS15-PB_TERT_6mA_A_locus_phased.svg"),
    subs  = c("5mC", "6mA")
  )
)

# ── Layout constants (all in mm, matching A4 = 210 × 297 mm) ─────────────────
PAGE_W   <- 210
MARGIN   <-   5
GAP      <-   3
LABEL_H  <-   7
FONT_PT  <-  15   # panel title
LABEL_PT <-  15   # panel letter

# The canvas is in mm (viewBox units = mm), and librsvg resolves a "pt" font-size as
# pt * 96/72 USER UNITS -- i.e. 9pt would come out 12 mm tall, four times the intent.
# Convert the point sizes to mm explicitly so the labels render at their stated size.
PT_MM    <- 25.4 / 72

# Panel titles and the 5mC/6mA sub-labels.
TITLE_FAMILY <- "Arial, Helvetica, sans-serif"

# Panel letters. NOTE: Lucida Grande is a macOS system font and is NOT installed here --
# fontconfig falls back to DejaVu Sans, so this build renders the letters in DejaVu Sans,
# not Lucida. Arial is likewise absent and resolves to Nimbus Sans, its metric-compatible
# clone, which is visually near-identical. Both stacks resolve properly on a machine that
# has the real fonts. make_figure6_methylation.sh points matplotlib at the panel font.
LABEL_FAMILY <- "Lucida Grande, Lucida Sans Unicode, Lucida Sans, sans-serif"
SUB_H    <-   5   # height of the 5mC/6mA sub-label strip within a panel
SUB_PT   <-   8
SUB_INDENT <- 8   # left indent of the 5mC/6mA sub-labels, mm

# ── Output paths ──────────────────────────────────────────────────────────────
OUT_SVG <- "methylation_locus_panels_tert_fam50b.svg"
OUT_PDF <- "methylation_locus_panels_tert_fam50b.pdf"

# ── Helper: extract viewBox from an SVG document ──────────────────────────────
get_viewbox <- function(doc) {
  vb <- xml_attr(doc, "viewBox")
  if (!is.na(vb)) {
    v <- as.numeric(strsplit(trimws(vb), "[[:space:],]+")[[1]])
    return(list(x = v[1], y = v[2], w = v[3], h = v[4]))
  }
  w <- as.numeric(gsub("[^0-9.]", "", xml_attr(doc, "width")))
  h <- as.numeric(gsub("[^0-9.]", "", xml_attr(doc, "height")))
  list(x = 0, y = 0, w = w, h = h)
}

# ── Helper: prefix all IDs and their references inside an SVG document ────────
# Same purpose as Fig5/make_figure5.R's prefix_ids(): namespace every id= and every
# reference to it so the four methylartist SVGs cannot collide once nested. Fig5 walks
# every node once per id, which is O(nodes x ids); these panels carry up to ~1,400 ids
# each and that does not terminate in reasonable time. This does the same rewrite as
# three vectorised passes over the serialised document instead.
prefix_ids_text <- function(txt, prefix) {
  txt <- gsub('(\\s)id="', sprintf('\\1id="%s', prefix), txt, perl = TRUE)
  txt <- gsub('url\\(#', sprintf('url(#%s', prefix), txt, perl = TRUE)
  txt <- gsub('href="#', sprintf('href="#%s', prefix), txt, perl = TRUE)
  txt
}

# ── Read all SVGs ─────────────────────────────────────────────────────────────
message("Reading SVGs...")
ALL_SVGS <- unlist(lapply(PANELS, `[[`, "svgs"))
missing  <- ALL_SVGS[!file.exists(ALL_SVGS)]
if (length(missing) > 0) {
  stop("missing input SVG(s):\n  ", paste(missing, collapse = "\n  "),
       "\n  Run make_figure6_methylation.sh first.", call. = FALSE)
}
docs <- setNames(lapply(ALL_SVGS, read_xml), ALL_SVGS)
vbs  <- lapply(docs, get_viewbox)

# ── Compute layout ────────────────────────────────────────────────────────────
panel_w  <- PAGE_W - 2 * MARGIN
plot_hs  <- sapply(vbs, function(v) panel_w * (v$h / v$w))  # named by SVG path

# Each lettered panel = its title strip, then one sub-label + plot per modification.
panel_heights <- vapply(PANELS, function(p) {
  LABEL_H + sum(SUB_H + plot_hs[p$svgs]) + (length(p$svgs) - 1) * GAP
}, numeric(1))

total_h <- MARGIN + sum(panel_heights) + (length(PANELS) - 1) * GAP + MARGIN

# ── Build root SVG ────────────────────────────────────────────────────────────
message("Assembling combined SVG...")
root <- xml_new_root("svg",
  xmlns             = "http://www.w3.org/2000/svg",
  `xmlns:xlink`     = "http://www.w3.org/1999/xlink",
  version           = "1.1",
  width             = sprintf("%.4fmm", PAGE_W),
  height            = sprintf("%.4fmm", total_h),
  viewBox           = sprintf("0 0 %.4f %.4f", PAGE_W, total_h)
)

xml_add_child(root, "rect",
  x = "0", y = "0",
  width  = as.character(PAGE_W),
  height = as.character(total_h),
  fill   = "white"
)

y <- MARGIN
k <- 0  # running SVG index, for unique id prefixes

add_text <- function(label, x, y, pt, family, anchor = "start",
                     weight = "bold") {
  xml_add_child(root, "text",
    label,
    x             = sprintf("%.4f", x),
    y             = sprintf("%.4f", y),
    `font-family` = family,
    `font-size`   = sprintf("%.4f", pt * PT_MM),
    `font-weight` = weight,
    `text-anchor` = anchor,
    fill          = "black"
  )
}

for (p in PANELS) {
  # Panel letter at the left margin; title centred across the page.
  add_text(p$label, MARGIN, y + LABEL_H * 0.75, LABEL_PT, LABEL_FAMILY)
  add_text(p$title, PAGE_W / 2, y + LABEL_H * 0.75, FONT_PT, TITLE_FAMILY,
           anchor = "middle")
  y <- y + LABEL_H

  for (j in seq_along(p$svgs)) {
    k  <- k + 1
    f  <- p$svgs[j]
    vb <- vbs[[f]]
    ph <- plot_hs[[f]]

    # Modification sub-label, indented under the panel title
    add_text(p$subs[j], MARGIN + SUB_INDENT, y + SUB_H * 0.75, SUB_PT,
             TITLE_FAMILY)
    y <- y + SUB_H

    nested <- xml_add_child(root, "svg",
      x                   = sprintf("%.4f", MARGIN),
      y                   = sprintf("%.4f", y),
      width               = sprintf("%.4f", panel_w),
      height              = sprintf("%.4f", ph),
      viewBox             = sprintf("%.4f %.4f %.4f %.4f", vb$x, vb$y, vb$w, vb$h),
      preserveAspectRatio = "xMidYMid meet"
    )

    doc_clone <- read_xml(prefix_ids_text(as.character(docs[[f]]),
                                          sprintf("p%d_", k)))

    for (child in xml_children(doc_clone)) {
      xml_add_child(nested, child)
    }

    y <- y + ph
    if (j < length(p$svgs)) y <- y + GAP
  }

  y <- y + GAP
}

# ── Write outputs ─────────────────────────────────────────────────────────────
message("Writing SVG...")
write_xml(root, OUT_SVG)

message("Converting to PDF...")
svg_to_pdf(OUT_SVG, OUT_PDF)

message("Done.\n  ", OUT_SVG, "\n  ", OUT_PDF)
