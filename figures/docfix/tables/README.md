# figures/docfix/tables

Generators for the Notion tables (2026-12-17 table cleanup): one value per cell,
unit in the row or column header, key-point line above each table, red = tight,
blue = setup rows, † = passes at the largest error scanned.

- `mk.py`: Notion `<table>` writer with row and cell colors.
- `opt.py`: Optical design 4.3a (separation, pupil walk) and 4.3b (rows, field lens).
- `m1.py`, `m2.py`: Model 1 and Model 2 tables.
Values come from `simulations/lim3d/results/*.json`, `simulations/sep3d/sep3d.json` and the model pages.
