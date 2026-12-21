HTC defaults
============

``create_system`` uses the Wang biochemical yield response anchored to the
food-waste temperature/time/solids correlations, with staged feed/dryer heat
recovery. The equipment defaults are 220 C, one hour, 20% slurry solids.
The root ``technologies.create_htc_system`` and comparison driver use this API.

Default Wang assumptions are defined in ``wang_yields.default_options()``:
ash-free solid CHONS C/H/O/N/S = 0.60/0.06/0.29/0.05/0, CO2-C fraction 0.02,
ash retention 0.90, nonstructural carbohydrate to cellulose predictor and
unresolved organics to lignin predictor. These are conditional screening
assumptions, not measured mixed-waste properties. Explicit ``wang_options``
can override them. No new biochemical composition is imposed on the feed.

``WangOptions(heat_network='staged', ...)`` selects the default costed network.
``heat_network='legacy'`` loads ``legacy/heat_network.py``; the previous
``'existing'`` spelling remains a compatibility alias.

The K23 conversion and kinetics are in ``legacy/conversion.py`` and
``legacy/kinetics.py``. Select them explicitly with ``yield_model='k23'``.
The earlier elemental-retention implementation is in ``legacy/elemental.py``.
Legacy files are Git-ignored archives and are not imported by default runs.
Their scientific limitations are recorded in ``legacy/K23_README.rst``.

Sources: https://doi.org/10.1016/j.renene.2021.11.001 Table 2 and
https://doi.org/10.3390/en15155342 Tables 1 and 6. Composition-condition
separability, unresolved predictor mapping and indirect-dryer costing remain
conditional. Run analysis scripts and outputs inside Git-ignored ``tmp/``.
