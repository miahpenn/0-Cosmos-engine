"""Retained-increment R23 geometry on the manufactured P4 lattice wall.

Internal arrays run from the wall to the centre. The ghosts extend each
primitive before physical metric fields are formed. Keep the grouping of
small increments reproducible when evaluating the frozen readers.
"""

import numpy as np

WALL_NEUMANN = np.array([[17, 9, -5, 1], [-135, 265, -135, 27]], float) / 22
WALL_VALUE = np.array([[-4, 2, -4 / 5, 1 / 7], [-30, 20, -9, 12 / 7]])
FACE_VALUE = np.array([128 / 35, 128 / 7])
WALL_SLOPE = np.array([93, -229, 225, -111, 22], float) / 24


def _power_offset(offset, power):
    """Return (1 + offset)**power - 1 for real and complex probes."""
    return np.expm1(2 * power * np.arctanh(offset / (2 + offset)))


def _extend(field, *, face=None):
    if face is None:
        wall = WALL_NEUMANN @ field[:4]
        centre = field[:-3:-1]
    else:
        wall = WALL_VALUE @ field[:4] + FACE_VALUE * face
        centre = -field[:-3:-1]
    return np.r_[wall[::-1], field, centre]


def _extend_metric(offset, radius, power):
    shell = -radius[2:-2] ** 3 * _power_offset(offset, power)
    wall = _power_offset(-(WALL_NEUMANN @ shell[:4]) / radius[1::-1] ** 3, 1 / power)
    return np.r_[wall[::-1], offset, offset[:-3:-1]]


def _d4(field, h):
    return (8 * (field[1:-3] - field[3:-1]) - (field[:-4] - field[4:])) / (12 * h)


def _dd4(field, h):
    centre = field[2:-2]
    return (16 * ((field[1:-3] - centre) + (field[3:-1] - centre))
            - ((field[:-4] - centre) + (field[4:] - centre))) / (12 * h * h)


def _d6_inner(field, h):
    """R23 derivative of the even A offset, except on the two wall rows."""
    extended = np.r_[field, field[-5]]
    j = np.arange(4, len(extended) - 3)
    return (
        45 * (extended[j-1] - extended[j+1])
        - 9 * (extended[j-2] - extended[j+2])
        + extended[j-3] - extended[j+3]
    ) / (60 * h)


def manufacture_offsets(cells, trace, shear, trace_offset):
    """Build the four retained offsets directly from the analytic R13 fields."""
    index = np.arange(cells) + .5
    radius = 12 - (12 / cells) * index
    X = np.expm1(np.log1p((radius * (trace / 3 - shear / 2)) ** 2) / 6)
    fraction = index / cells
    lapse = -(trace_offset * 12) ** 2 * ((fraction * (2 - fraction)) ** 2 / 10)
    return np.stack([_power_offset(X, -4), X * (2 + X), X, shear, trace, lapse])


class RetainedGrid:
    def __init__(self, cells):
        self.cells = cells
        self.h = 12 / cells
        self.radius = 12 - self.h * (np.arange(-2, cells + 2) + .5)

    def _geometry(self, state):
        a_offset, b_offset, X_offset, shear, trace, lapse_offset = state
        r, h = self.radius, self.h
        a = _extend_metric(a_offset, r, -.75)
        b = _extend_metric(b_offset, r, 1.5)
        X = _extend(X_offset)
        radial, angular = 1 + a[2:-2], 1 + b[2:-2]
        metric_connection = (_d4(a, h) / (2 * radial * radial)
                             - _d4(b, h) / (radial * angular)
                             + 2 * (a[2:-2] - b[2:-2]) / (r[2:-2] * radial * angular))
        S = (_power_offset(b, .5) - X) / (1 + X)
        A = (a - X * (2 + X)) / (1 + X) ** 2
        weighted_shear = r[2:-2] ** 3 * (1 + b_offset) ** 1.5 * shear
        wall_shear = (WALL_NEUMANN @ weighted_shear[:4]) / (r[1::-1] ** 3 * (1 + b[1::-1]) ** 1.5)
        shear = np.r_[wall_shear[::-1], shear, shear[:-3:-1]]
        return a, b, X, S, A, shear, _extend(trace), _extend(lapse_offset), metric_connection

    def _radius_derivatives(self, S):
        h, r = self.h, self.radius
        direct = _d4(r * S, h)
        slope = direct.copy()
        second = _dd4(r * S, h)
        dS = _d4(S, h)
        slope[2:] = (S[2:-2] + r[2:-2] * dS)[2:]
        second[2:] = (2 * dS + r[2:-2] * _dd4(S, h))[2:]
        return direct, slope, second, dS

    def _sectional(self, a, b, X, S, A, slope, dS, r, R):
        section = (A - slope * (2 + slope)) / ((1 + A) * R ** 2)
        section[2:] = (((a - b) / (X * r) ** 2 - 2 * (1 + S) * dS / r - dS ** 2)
                       / ((1 + A) * (1 + S) ** 2))[2:]
        return section

    def assemble(self, state, *, uniform):
        a, b, X, S, A, T, K, L, metric_connection = self._geometry(state)
        r, h = self.radius[2:-2], self.h
        interior = slice(2, -2)
        p, q, x = 1 + a[interior], 1 + b[interior], 1 + X[interior]
        shear, trace, lapse = T[interior], K[interior], 1 + L[interior]
        R, radial = r * (1 + S[interior]), 1 + A[interior]
        direct_slope, slope, second, dS = self._radius_derivatives(S)
        dA = _d4(A, h)
        radial_connection = dA / (2 * radial)
        radial_ricci = -2 * (second - radial_connection * (1 + slope)) / (radial * R)
        section = self._sectional(a[interior], b[interior], x, S[interior], A[interior], slope, dS, r, R)
        d_lapse = _d4(L, h)
        hess = (_dd4(L, h) - radial_connection * d_lapse) / radial
        lap = hess + 2 * (1 + slope) * d_lapse / (radial * R)

        # Lambda is initialized from the metric once at this instant.
        shear_rate = -hess + lap / 3 + lapse * (radial_ricci - (2 * radial_ricci + 2 * section) / 3 + trace * shear)
        trace_rate = -lap + lapse * (1.5 * shear * shear + trace * trace / 3)
        d_shear = _d4(T, h)
        momentum = d_shear - 2 * _d4(K, h) / 3 + 3 * shear * (1 + direct_slope) / R
        connection_rate = (-2 * (shear * d_lapse + lapse * d_shear) / p - 6 * lapse * shear / (r * q)
                           + 2 * lapse * momentum / p + 2 * lapse * shear * metric_connection)
        rates = np.stack([-2 * p * lapse * shear, q * lapse * shear, x * lapse * trace / 3,
                          shear_rate, trace_rate, np.zeros_like(lapse), connection_rate])

        wall_integrand = r ** 3 * q ** 1.5 * (shear_rate + 1.5 * shear * rates[1] / q)
        wall_slope = WALL_SLOPE @ (wall_integrand[:5] - wall_integrand[0]) / h
        if uniform:
            active = slice(2, None)
            error = _d6_inner(A, h) - dA[active]
            A_inner, R_inner = radial[active], R[active]
            Rp = (1 + S[interior] + r * dS)[active]
            hessian_change = -error * d_lapse[active] / (2 * A_inner * A_inner)
            ricci_change = error * Rp / (A_inner * A_inner * R_inner)
            rates[3, active] += lapse[active] * ricci_change / 3 - 2 * hessian_change / 3
            rates[4, active] += -hessian_change
            # Only the last three summands here are in the modified strip.
            wall_change = np.zeros(5)
            wall_change[2:] = r[2:5] ** 3 * q[2:5] ** 1.5 * (rates[3, 2:5] - shear_rate[2:5])
            wall_slope += WALL_SLOPE @ wall_change / h
        return metric_connection, rates, wall_slope

    def read(self, state, connection):
        a, b, X, S, A, T, K, _, metric_connection = self._geometry(state)
        h, r = self.h, self.radius[2:-2]
        j = slice(2, -2)
        p, q, x = 1 + a[j], 1 + b[j], 1 + X[j]
        shear, trace = T[j], K[j]
        radial, R = 1 + A[j], r * (1 + S[j])
        _, slope, second, dS = self._radius_derivatives(S)
        radial_ricci = -2 * (second - _d4(A, h) * (1 + slope) / (2 * radial)) / (radial * R)
        section = self._sectional(a[j], b[j], x, S[j], A[j], slope, dS, r, R)
        C = connection - metric_connection
        extrinsic = 2 * trace * trace / 3 - 1.5 * shear * shear
        H = 2 * (radial_ricci + section) + x * x * _d4(_extend(C, face=0.), h) + extrinsic
        momentum = _d4(T, h) - 2 * _d4(K, h) / 3
        M = momentum + 3 * shear * (1 + slope) / R

        # Independent pinned bracket, including the moving Lambda face.
        a_wall = 1.5 * a[2] - .5 * a[3]
        face = 2 * _power_offset(a_wall, .75) ** 2 / (12 * (1 + a_wall))
        ap, bp = _d4(a, h), _d4(b, h)
        cp = -_d4(X, h) / (2 * x)
        cpp = -(_dd4(X, h) / x - (_d4(X, h) / x) ** 2) / 2
        bracket = (_dd4(a, h) / (2 * p) + _dd4(b, h) / q - p * _d4(_extend(connection, face=face), h)
                   - (ap / p) ** 2 + .5 * (bp / q) ** 2 + 2 * (3 - p / q) * bp / (r * q)
                   + 4 * (b[j] - a[j]) / (q * r * r) + 8 * (cpp + cp ** 2)
                   - 8 * cp * (ap / (2 * p) - bp / q - 2 / r))
        pinned_H = extrinsic - x * x * bracket / p
        pinned_M = momentum + 6 * shear * cp + 1.5 * shear * (2 / r + bp / q)
        return np.column_stack([H, M, pinned_H, pinned_M, C])[::-1]
