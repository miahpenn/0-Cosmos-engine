"""High-precision cross-check of the first two scalar rows on binary64 data."""
from decimal import Decimal, localcontext


def centre_reference(grid, state, rows):
    # Six positive samples cover both levels of the connection derivative.
    with localcontext() as ctx:
        ctx.prec = 80
        h = Decimal.from_float(float(grid.dr))

        def rounded(values):
            return [Decimal.from_float(float(v)) for v in values[:6]]

        a, b, x, lam = map(rounded, (state.a, state.b, state.X, state.Lambda))
        A = [ai/xi**2 for ai, xi in zip(a, x)]
        S = [bi.sqrt()/xi for bi, xi in zip(b, x)]

        def derivative(y, i, *, odd=False, second=False):
            weights = (-1, 16, -30, 16, -1) if second else (1, -8, 0, 8, -1)
            values = [y[j] if j >= 0 else (-1 if odd else 1)*y[-j-1]
                      for j in range(i-2, i+3)]
            return sum(w*v for w, v in zip(weights, values))/(12*h**(2 if second else 1))

        delta = []
        for i in range(4):
            r = (2*i+1)*h/2
            metric = (derivative(a, i)/(2*a[i]**2) - derivative(b, i)/(a[i]*b[i])
                      + 2*(1/b[i]-1/a[i])/r)
            delta.append(lam[i]-metric)

        result = []
        for i in range(2):
            r = (2*i+1)*h/2
            radius = r*S[i]
            ds = derivative(S, i)
            first = S[i]+r*ds
            second = 2*ds+r*derivative(S, i, second=True)
            # Use the unfactored curvature identity in extended precision.
            angular = 2*(1-first**2/A[i])/radius**2
            radial = -4*(second-derivative(A, i)*first/(2*A[i]))/(A[i]*radius)
            connection = x[i]**2*derivative(delta, i, odd=True)
            total = angular+radial+connection
            diff = Decimal.from_float(float(rows["R"][i]))-total
            parts = dict(angular=angular, radial=radial, connection=connection)
            differences = {key: str(Decimal.from_float(float(rows[key][i])) - value)
                           for key, value in parts.items()}
            result.append(dict(term_differences=differences, angular=str(angular), radial=str(radial),
                               connection=str(connection), total=str(total),
                               binary64_minus_reference=str(diff)))
        return result
