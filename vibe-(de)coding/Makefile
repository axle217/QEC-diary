RUN = docker compose run --rm dev
.PHONY: build test report m0 m1 m2 m3 m4 m5 diagrams explanation
build:
	docker compose build
test:
	$(RUN) pytest
m0:
	$(RUN) pytest tests/test_m0_env.py
m1:
	$(RUN) python scripts/m1_memory.py
m2:
	$(RUN) python scripts/m2_unionfind.py
m3:
	$(RUN) python scripts/m3_surgery.py
m4:
	$(RUN) python scripts/m4_window.py
m5:
	$(RUN) python scripts/m5_compare.py
diagrams:
	$(RUN) python scripts/m3_diagrams.py
report:
	mkdir -p logs
	$(RUN) pytest -o addopts="" -p no:cacheprovider -v -s > logs/test_printout.txt 2>&1; tail -1 logs/test_printout.txt
EXPL = figures/diagrams/explanation
explanation:
	$(RUN) python scripts/diagram_explanation.py
	mkdir -p $(EXPL)/img
	docker run --rm -v "$(CURDIR)":/w python:3.12-slim sh -c "apt-get update -qq >/dev/null && apt-get install -y -qq libcairo2 >/dev/null && pip install -q --root-user-action=ignore cairosvg pillow && python /w/scripts/render_diagram_pngs.py /w/figures/diagrams /w/$(EXPL)/img"
	cd $(EXPL) && pdflatex -interaction=nonstopmode -halt-on-error diagrams_explained.tex >/dev/null && pdflatex -interaction=nonstopmode -halt-on-error diagrams_explained.tex | tail -2
