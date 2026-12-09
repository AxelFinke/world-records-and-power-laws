# Compile every tikzDevice figure in tex/figures/ to a PDF and copy it to Overleaf,
# and copy every LaTeX table in tex/tables/ to Overleaf.
# Usage:  make          (build all figures that are out of date, then sync figures and tables)
#         make -j4      (build in parallel)
#         make clean    (remove figure PDFs and LaTeX by-products; tables and Overleaf copies untouched)
#
# The figure .tex files are created by running src/main.R (via save_figure() in src/utils.R);
# this Makefile only compiles them and copies the results to Overleaf.

FIG_DIR   := tex/figures
TABLE_DIR := tex/tables

OVERLEAF_DIR       := $(HOME)/Dropbox/Apps/Overleaf/running_world_records_envelope_model
OVERLEAF_FIG_DIR   := $(OVERLEAF_DIR)/figures
OVERLEAF_TABLE_DIR := $(OVERLEAF_DIR)/tables

# Figures: tex/figures/<name>.tex -> tex/figures/<name>.pdf -> <Overleaf>/figures/<name>.pdf
FIG_TEX  := $(wildcard $(FIG_DIR)/*.tex)
FIG_PDF  := $(FIG_TEX:.tex=.pdf)
FIG_COPY := $(patsubst $(FIG_DIR)/%.pdf,$(OVERLEAF_FIG_DIR)/%.pdf,$(FIG_PDF))

# Tables: tex/tables/<name>.tex -> <Overleaf>/tables/<name>.tex (copied as is, not compiled)
TABLE_TEX  := $(wildcard $(TABLE_DIR)/*.tex)
TABLE_COPY := $(patsubst $(TABLE_DIR)/%.tex,$(OVERLEAF_TABLE_DIR)/%.tex,$(TABLE_TEX))

all: $(FIG_PDF) $(FIG_COPY) $(TABLE_COPY)

# figpreamble.tex is listed as a dependency so that changing fonts etc. rebuilds everything.
# TEXINPUTS makes LaTeX look in the figure folder as well: tikzDevice refers to raster
# images (e.g., colour bars, <name>_ras1.png) by their bare file name.
$(FIG_DIR)/%.pdf: $(FIG_DIR)/%.tex figpreamble.tex
	TEXINPUTS="$(FIG_DIR):$$TEXINPUTS" pdflatex -interaction=nonstopmode -halt-on-error -output-directory=$(FIG_DIR) $(firstword $^)

# Copy a figure PDF to Overleaf only when the local one is newer
$(OVERLEAF_FIG_DIR)/%.pdf: $(FIG_DIR)/%.pdf | $(OVERLEAF_FIG_DIR)
	cp $< $@

# Copy a table to Overleaf only when the local one is newer
$(OVERLEAF_TABLE_DIR)/%.tex: $(TABLE_DIR)/%.tex | $(OVERLEAF_TABLE_DIR)
	cp $< $@

# Create the Overleaf folders if they don't exist yet
$(OVERLEAF_FIG_DIR) $(OVERLEAF_TABLE_DIR):
	mkdir -p $@

clean:
	rm -f $(FIG_DIR)/*.pdf $(FIG_DIR)/*.aux $(FIG_DIR)/*.log

.PHONY: all clean
.DELETE_ON_ERROR:
