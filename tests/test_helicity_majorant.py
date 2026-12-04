"""Regression tests for randomized-helicity stage-1 majorants."""

from exclurad_py.generator.events import Generator


def _generator(helicity):
    generator = Generator.__new__(Generator)
    generator.helicity = helicity
    generator._born = lambda Q2, W2, t, phi, h: {
        -1: 6.0,
        +1: 1.5,
    }[h]
    return generator


def test_randomized_helicity_uses_both_signs():
    generator = _generator(0)
    assert generator._proposal_born_envelope(1.0, 4.0, -0.2, 0.3) == 6.0


def test_fixed_helicity_uses_only_requested_sign():
    generator = _generator(+1)
    assert generator._proposal_born_envelope(1.0, 4.0, -0.2, 0.3) == 1.5


def main():
    test_randomized_helicity_uses_both_signs()
    test_fixed_helicity_uses_only_requested_sign()
    print("OK: randomized-helicity majorant envelopes both beam signs")


if __name__ == "__main__":
    main()
