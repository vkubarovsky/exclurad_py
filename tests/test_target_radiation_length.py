"""The pre-vertex radiator must use the target's own radiation length.

Until this field existed the radiator divided by a hardcoded 890.4 cm for
every target.  The RG-B neutron cards (rad_pi0n_rgb_*, rad_etan_rgb_*) run
on deuterium with itarg = 1, so their bt was 890.4/769.1 = 1.158 times too
small -- 13.6% of the pre-vertex energy loss, silently missing.
"""

from exclurad_py.core.constants import X0_CM
from exclurad_py.generator.events import _resolve_X0


def test_default_is_LH2_and_matches_the_old_hardcoded_value():
    # The number the radiator used before this field existed.  If this ever
    # changes, every pre-2026-12 sample becomes unreproducible.
    x0, source = _resolve_X0("LH2", 0.0)
    assert x0 == 890.4
    assert source == "table LH2"


def test_deuterium_comes_from_the_table():
    x0, source = _resolve_X0("LD2", 0.0)
    assert x0 == 769.1
    assert source == "table LD2"
    # the error this field exists to remove
    assert abs(X0_CM["LH2"] / X0_CM["LD2"] - 1.0) > 0.15


def test_explicit_X0_wins_and_the_material_becomes_a_label():
    # RG-C: NH3 beads in liquid helium, packing fraction ~0.6.  The number
    # belongs to the campaign, not to a table of constants.
    x0, source = _resolve_X0("NH3-LHe", 79.0)
    assert x0 == 79.0
    assert source == "card"


def test_explicit_X0_overrides_a_known_material_too():
    x0, source = _resolve_X0("LD2", 800.0)
    assert x0 == 800.0
    assert source == "card"


def test_unknown_material_without_X0_is_an_error_not_a_fallback():
    # The whole point: never quietly radiate through hydrogen again.
    # Plain try/except rather than pytest.raises, so this file also runs as a
    # script -- pytest is not installed on every machine this repo is used on.
    try:
        _resolve_X0("NH3", 0.0)
    except ValueError as exc:
        assert "unknown target material" in str(exc)
        assert "target_X0" in str(exc)
    else:
        raise AssertionError("unknown material without X0 must raise")


def test_zero_and_none_mean_take_it_from_the_material():
    assert _resolve_X0("LD2", 0.0)[1] == "table LD2"
    assert _resolve_X0("LD2", None)[1] == "table LD2"
    assert _resolve_X0(None, 0.0) == (890.4, "table LH2")


def main():
    test_default_is_LH2_and_matches_the_old_hardcoded_value()
    test_deuterium_comes_from_the_table()
    test_explicit_X0_wins_and_the_material_becomes_a_label()
    test_explicit_X0_overrides_a_known_material_too()
    test_zero_and_none_mean_take_it_from_the_material()
    test_unknown_material_without_X0_is_an_error_not_a_fallback()
    print("OK: target radiation length resolves from material or card")


if __name__ == "__main__":
    main()
