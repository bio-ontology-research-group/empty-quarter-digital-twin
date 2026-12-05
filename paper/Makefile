# Build the supplement first so that the main text can resolve its references to supplementary items (package xr).
PDFLATEX = pdflatex -interaction=nonstopmode -halt-on-error

all: build

# The supplement cites the bibliography and refers to main-text items, and the main text refers to supplementary items
# (package xr in both), so the supplement is built before and after the main text.
build:
	$(PDFLATEX) supplementary.tex
	bibtex supplementary
	$(PDFLATEX) supplementary.tex
	$(PDFLATEX) main.tex
	bibtex main
	$(PDFLATEX) main.tex
	$(PDFLATEX) supplementary.tex
	$(PDFLATEX) supplementary.tex
	$(PDFLATEX) main.tex
	$(PDFLATEX) main.tex

.PHONY: all build
