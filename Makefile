PY ?= python3

.PHONY: test figures clean

test:
	$(PY) -m pytest -q

figures:
	$(PY) code/make_figures.py

clean:
	rm -rf __pycache__ .pytest_cache
	rm -f results/figures/*.png
