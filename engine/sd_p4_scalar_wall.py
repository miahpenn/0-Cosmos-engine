"""Default-off posting of the reflecting scalar field's wall traction (zero time, no step).

Kept out of engine/lattice_wall.py, which is a source-pinned path of the Ricci audit. That module's
``wall_face_fluxes`` posts fluid wall pressure only; this is the scalar counterpart. No fluid, packet
or production path imports it.
"""
import numpy as np


def scalar_wall_exchange(stage, proper_displacement, *, wall_radial_scale, enabled=False):
    """Default-off posting of the reflecting scalar field's wall traction, once, as a field/wall pair.

    ``stage`` is an ``engine.sd_p4_field_source.FieldStage`` receipt prepared for this same stage, and
    ``wall_radial_scale`` is the face radial scale L(W) that was passed to it. The posted force is the
    exact endpoint variation of the legacy field action (K + U + G1 + G2, two-hop width held at the
    declared uniform fine h), per proper wall length: F = -(dH/dy_W) / L(W). It is recomputed here from
    the itemized legs and L(W), and the receipt's own force and endpoint fields must agree with it
    exactly; a substituted force (the W1 readback, say) is refused. ``lattice_wall.wall_face_fluxes`` posts
    fluid wall pressure only; this is the scalar counterpart, and it touches no fluid or packet path.

    The receipt is built on the W1-face clock with N(W) = 1 enforced, so a posting per coordinate time
    is already per wall proper time; it is not divided by N(W) again. The W1-face traction is returned
    as a separate readback and is never posted. The moving-width endpoint is not used.
    Returns (field_work, wall_work, readback) with field_work = -F * dl and wall_work = +F * dl.
    """
    from .sd_p4_field_source import CLOCK, FieldStage
    if enabled is not True:
        raise ValueError("explicit scalar wall-traction opt-in required")
    if not isinstance(stage, FieldStage) or stage.clock != CLOCK:
        raise ValueError("a W1-face-clock field-stage receipt is required")
    dl = float(proper_displacement)
    L_W = float(wall_radial_scale)
    if not (np.isfinite(dl) and np.isfinite(L_W) and L_W > 0.0):
        raise ValueError("finite proper displacement and positive wall radial scale required")
    legs = np.asarray(stage.endpoint_legacy_legs, dtype=float)
    if legs.shape != (4,) or not np.all(np.isfinite(legs)):
        raise ValueError("receipt must carry the four finite itemized legacy endpoint legs")
    # No nearest link touches the wall. The fixed-h two-link mass term
    # makes a nonpositive contribution to the coordinate endpoint gradient.
    if legs[2] != 0.0 or legs[3] > 0.0:
        raise ArithmeticError("invalid signed fixed-h G1/G2 endpoint legs")
    endpoint = float(np.sum(legs))
    force = -endpoint / L_W
    if (stage.boundary_field_dH_dcoordinate_wall != endpoint
            or stage.exact_discrete_traction_on_wall != force or not np.isfinite(force)):
        raise ArithmeticError("receipt force does not match its legacy endpoint legs and L(W)")
    work = force * dl
    if not np.isfinite(work):
        raise ArithmeticError("nonfinite scalar wall work")
    readback = dict(
        dH_dy_legs=dict(K=float(legs[0]), U=float(legs[1]), G1=float(legs[2]), G2=float(legs[3])),
        posted_force=force,
        wall_radial_scale=L_W,
        w1_face_traction=float(stage.wall_traction_on_wall),
        moving_width_force=float(stage.moving_width_traction_on_wall),
        clock=stage.clock,
        posted_once=True,
    )
    return -work, work, readback
