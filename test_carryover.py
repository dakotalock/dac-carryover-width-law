import unittest
import random
from itertools import product
from fractions import Fraction as Q
from carryover import design,interval,response,tent


def d2(v):
    return [c-2*b+a for a,b,c in zip(v,v[1:],v[2:])]


class CarryoverTests(unittest.TestCase):
    def test_width_law_and_distinct_placements(self):
        for p in range(1,81):
            d=design(p)
            self.assertEqual(d.width_factor,((p+1)**2)//4)
            self.assertEqual(len(d.terms),(p+1)//2)
            self.assertEqual(sum(w for _,w in d.terms),Q(d.width_factor,2))
            for j in range(p) if p <= 25 else ():
                basis=[int(i==j) for i in range(p)]
                y=[-v for v in response(d.states,basis)]
                self.assertEqual(interval(d,y,0),(1,1,1))

    def test_universal_tent_perturbation(self):
        for p in range(1,10):
            for word in product((0,1),repeat=p+2):
                self.assertLessEqual(abs(d2(response(word,tent(p)))[-1]),2)

    def test_indistinguishable_worlds_attain_width(self):
        for p in range(1,12):
            d=design(p)
            base=[Q(10)]*p
            y=[420+i-v for i,v in enumerate(response(d.states,base))]
            lo,hi,_=interval(d,y,1)
            for sign,end in ((-1,lo),(1,hi)):
                g=[10+sign*Q(v,2) for v in tent(p)]
                bg=[value+h for value,h in zip(y,response(d.states,g))]
                self.assertTrue(all(abs(x)<=1 for x in d2(bg)))
                self.assertEqual(sum(g),end)

    def test_noise_slack_attains_estimator_radius(self):
        d=design(5)
        K,e=Q(2),Q(1,4)
        y=[K*t*(t-1)/2-z for t,z in enumerate(response(d.states,[2]*5))]
        for t,_ in d.terms:
            y[t-2]+=e
            y[t-1]-=e
            y[t]+=e
        lo,hi,est=interval(d,y,K,e)
        self.assertEqual(lo,10)
        self.assertEqual(hi-lo,d.width_factor*(K+4*e))

    def test_random_traces(self):
        rng=random.Random(581)
        for _ in range(250):
            p=rng.randrange(1,8)
            d=design(p)
            g=[Q(rng.randrange(0,32),8) for _ in range(p)]
            b=[Q(400),Q(400)]
            for _ in range(len(d.states)-2):
                b.append(2*b[-1]-b[-2]+Q(rng.randrange(-8,9),8))
            y=[z-v+Q(rng.randrange(-2,3),8) for z,v in zip(b,response(d.states,g))]
            lo,hi,_=interval(d,y,1,Q(1,4))
            self.assertLessEqual(lo,sum(g))
            self.assertLessEqual(sum(g),hi)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            design(0)
        with self.assertRaises(ValueError):
            interval(design(2),[0],1)
        with self.assertRaises(ValueError):
            interval(design(2),[0]*4,-1)


if __name__=="__main__":
    unittest.main()
