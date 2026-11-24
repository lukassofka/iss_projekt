DOC = xsofkal00

all: $(DOC).pdf

$(DOC).pdf: $(DOC).tex $(wildcard ../img/*.png)
	xelatex -interaction=nonstopmode -halt-on-error $(DOC).tex
	xelatex -interaction=nonstopmode -halt-on-error $(DOC).tex

clean:
	rm -f $(DOC).aux $(DOC).log $(DOC).out $(DOC).toc build.log

.PHONY: all clean
