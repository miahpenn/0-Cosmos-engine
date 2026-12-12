"""Exercise both production manifest readers without solving a wall."""
from engine import structured_production_predictor, structured_production_primary


def test_pinned_predictor_manifests_ship_with_checkout():
    explicit = structured_production_predictor._manifest()
    primary = structured_production_primary._manifest()
    assert isinstance(explicit, dict) and explicit
    assert isinstance(primary, dict) and primary
