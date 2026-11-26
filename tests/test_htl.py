#!/usr/bin/env python3
# -*- coding: utf-8 -*-

'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:

    Yalin Li <mailto.yalin.li@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''

__all__ = ('test_htl', 'test_htl_reversed_splitter_recycle')


def test_htl():
    from numpy.testing import assert_allclose
    from exposan import htl

    rtol = 5e-2
    kwargs = dict(
        feedstock='sludge',
        plant_size=False,
        ternary=False,
        high_IRR=False,
        exclude_sludge_compositions=False,
        include_HTL_yield_as_metrics=False,
        include_other_metrics=False,
        include_other_CFs_as_metrics=False,
        include_check=False,
        )

    # Baselines depend on two independent things:
    # - biosteam/thermosteam: released (2.54.0/0.54.2) or master (>=2.55.0/0.55.0);
    # - hensmith: the PyPI release (0.1.2) or git master, which has the same
    #   version string but a rewritten network synthesis (it adds ``hensmith._planner``).
    # Don't probe ``thermosteam.Network``: biosteam >=2.55 adds it as a compatibility
    # alias for old hensmith, so it no longer tells the stacks apart.
    import importlib.util
    import biosteam as bst
    from packaging.version import Version
    bst_master = Version(bst.__version__) >= Version('2.55')
    hensmith_master = importlib.util.find_spec('hensmith._planner') is not None
    all_baselines = {
        # released biosteam/thermosteam, PyPI hensmith
        (False, False): {
            'baseline': [2.683049, -27.623159, 24.137262, 102.096472],
            'no_P': [3.235468, 6.434865, 10.982505, -10.464207],
            'PSA': [2.044986, -66.961316, 45.230593, 282.584762],
            },
        # master biosteam/thermosteam, PyPI hensmith
        (True, False): {
            'baseline': [2.562068, -35.081915, 15.158588, 25.269086],
            'no_P': [3.121138, -0.613885, 2.497389, -83.068385],
            'PSA': [1.924005, -74.420137, 36.251841, 205.756707],
            },
        # master biosteam/thermosteam, git master hensmith
        (True, True): {
            'baseline': [2.593938, -33.117093, 21.147712, 76.515933],
            'no_P': [3.156198, 1.547675, 8.955719, -27.806706],
            'PSA': [1.956248, -72.432254, 42.311472, 257.606858],
            },
        }
    stack = (bst_master, hensmith_master)
    assert stack in all_baselines, (
        f'No htl baselines for this stack (biosteam {bst.__version__}, '
        f'hensmith master: {hensmith_master}).')
    baselines = all_baselines[stack]
    for ID, expected in baselines.items():
        m = htl.create_model(ID, **kwargs)
        assert_allclose(m.metrics_at_baseline().values, expected, rtol=rtol)


def test_htl_reversed_splitter_recycle():
    '''
    SP1/RSP1 (``ReversedSplitter``, H2SO4/H2 makeup) compute their split from
    AcidEx/MemDis/HT/HC's demand, but those units run *after* them in the
    network path -- so without an explicit recycle, resimulating the same
    ``System`` at a new ``plant_size`` reports the previous evaluation's
    demand, not the current one. Regression test for that: evaluating the
    same plant_size twice, with a very different plant_size evaluated in
    between, must give the same result both times.
    '''
    from numpy.testing import assert_allclose
    from chaospy import distributions as shape
    from exposan.htl import create_model

    model = create_model(
        plant_size=True, feedstock='sludge', include_CFs_as_metrics=False,
        include_other_metrics=False, include_other_CFs_as_metrics=False,
        )
    plant_size = model.parameters[-1]
    MDSP, GWP = [m for m in model.metrics if m.name in ('MDSP', 'GWP diesel')]

    plant_size.baseline = 150
    model.metrics_at_baseline()
    first = (MDSP.get(), GWP.get())

    plant_size.baseline = 800 # a very different scale in between
    model.metrics_at_baseline()

    plant_size.baseline = 150 # back to the original scale
    model.metrics_at_baseline()
    second = (MDSP.get(), GWP.get())

    assert_allclose(second, first, rtol=1e-3)


if __name__ == '__main__':
    test_htl()
    test_htl_reversed_splitter_recycle()
