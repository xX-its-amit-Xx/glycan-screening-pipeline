# one command reproduces every number: make all   (set GLYCAN_SCRATCH to a big-disk folder first if you like)
all: data docs test screen rescore controls md analyze dashboard
data:     ; python scripts/fetch_data.py && python scripts/run_redock.py && python scripts/run_sites.py
docs:     ; python scripts/render_docs.py
test:     ; python -m pytest -q tests
screen:   ; python scripts/run_screen.py --site hinge_pocket --max-heavy 60 && python scripts/run_screen.py --site kr_patch --max-heavy 60
rescore:  ; python scripts/run_rescore.py
controls: ; python scripts/run_mirror.py && python scripts/run_repeat.py && python scripts/run_cofactor.py
md:       ; python scripts/run_md.py --ps 1
analyze:  ; python scripts/analyze.py
dashboard:; python dashboard/build.py
