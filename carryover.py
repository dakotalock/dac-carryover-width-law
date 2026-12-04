"""Exact minimax bandwidth for a binary experiment with finite response memory."""
from dataclasses import dataclass
from fractions import Fraction as Q


@dataclass(frozen=True)
class Design:
    p: int
    states: tuple[int,...]
    terms: tuple[tuple[int,Q],...]  # observation endpoint, second-difference weight
    width_factor: int


def rat(x):
    if type(x) is int or isinstance(x,(str,Q)):
        return Q(x)
    raise TypeError("Use int, Fraction, or a rational/decimal string")


def tent(p):
    if type(p) is not int or p<1:
        raise ValueError("The number of gain taps must be a positive integer")
    return tuple(min(k+1,p-k) for k in range(p))


def design(p):
    factor=sum(tent(p))
    shape=tuple(j*(p+1-j) for j in range(p+2))
    states,terms=[],[]
    last=0
    for level in sorted(set(shape)-{0}):
        states.extend(int(x>=level) for x in reversed(shape))
        terms.append((len(states)-1,Q(level-last,2)))
        last=level
    return Design(p,tuple(states),tuple(terms),factor)


def interval(plan, outlet, curvature_cap, reading_radius=0):
    """Certified lower, upper, estimate; exact minimax width when reading_radius=0."""
    K,e=map(rat,(curvature_cap,reading_radius))
    if K<0 or e<0 or len(outlet)!=len(plan.states):
        raise ValueError("Require nonnegative caps and a complete, aligned outlet record")
    score=Q(0)
    for t,w in plan.terms:
        left,mid,right=map(rat,outlet[t-2:t+1])
        score+=w*(right-2*mid+left)
    radius=Q(plan.width_factor,2)*(K+4*e)
    return score-radius,score+radius,score


def response(states,gains):
    """Convolution with zero prehistory, useful for synthetic examples."""
    u=tuple(states)
    g=tuple(map(rat,gains))
    return [sum((g[j]*u[t-j] for j in range(min(len(g),t+1))),Q(0)) for t in range(len(u))]


if __name__=="__main__":
    for p in (1,2,3,5,9):
        d=design(p)
        y=[420+t-v for t,v in enumerate(response(d.states,[3]*p))]
        lo,hi,est=interval(d,y,1)
        print(f"{p} taps, {p-1} lag slots: {len(d.states)} input slots; "
              f"estimate {est}; interval [{lo}, {hi}] ppm, width {hi-lo} ppm.")
