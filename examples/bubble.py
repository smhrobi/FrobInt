"""Finite equal-mass bubble difference in four dimensions, below threshold."""
from flint import acb, ctx
import frobint as fi


def subtracted_bubble(r, digits=40):
    """Return B0(s;m,m) - B0(0;m,m) for the integer ratio r = s/m^2."""
    if type(r) is not int or not 0 <= r < 4:
        raise ValueError("This example accepts integral ratios in 0 <= s/m^2 < 4")
    if r == 0:
        return acb(0)
    # P(t) = 1 - r t(1-t), P(0) = 1. The inner integral of P'/P is log P.
    one = fi.ker([1], [1])
    dlog = fi.ker([-r, 2*r], [1, -r, r])
    value, _ = fi.G([one, dlog], [0, 1], digits=digits)
    return -value


if __name__ == "__main__":
    with ctx.workdps(55):
        for r in (1, 2, 3):
            beta = (acb(4)/r - 1).sqrt()
            reference = 2 - 2*beta*(1/beta).atan()
            result = subtracted_bubble(r)
            print("s/m^2 =", r, "  B0(s) - B0(0) =", result)
            assert abs(result - reference).upper() < 1e-38
