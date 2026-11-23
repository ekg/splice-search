.PHONY: all export sources registry derive log clean check

all: export sources registry derive log

export:
	python3 scripts/export_session_artifacts.py

sources:
	python3 scripts/fetch_sources.py

registry:
	python3 scripts/fetch_registry_data.py

derive:
	python3 scripts/unbound_exposure.py

log:
	python3 scripts/make_search_log.py

check:
	python3 -m unittest discover -s tests
	python3 scripts/verify.py
	python3 scripts/unbound_exposure.py

clean:
	rm -rf data/raw data/sources/abstracts data/trials/NCT*.json
