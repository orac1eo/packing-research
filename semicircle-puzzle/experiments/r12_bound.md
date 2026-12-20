# Round 12 D — Angular occupancy and annular area

For fifteen unit semicircles with disjoint interiors contained in a disk
of radius R, the following shell argument proves R > 2.7766. It uses
only area, circle geometry and rational estimates of elementary functions.
This improves the strict-packing lower bound in `paper/annulus.tex`.
A final section extends the angular occupancy step to the idealized
polygon scoring model with its positive area tolerance.

## Setting

The area bound is R >= sqrt(15/2), so we may assume 2.738 < R < 2.78;
otherwise the conclusion already holds. Write

    rho = R - 1,   D = 1/2,   h = D/(2 rho),
    B = (4 sqrt(2)/3) h^(3/2) = (2/3)(D/rho)^(3/2).

Thus 1.738 < rho < 1.78 and 0.140 < h < 0.144. For each semicircle,
let A be its area in the annulus R^2-D < |q|^2 <= R^2. Rotate the
coordinates so its unit disk center is (d,0), with d >= 0, and write
q=(d+x,y). The semicircle is the intersection of x^2+y^2 <= 1
with n_x x + n_y y >= 0, where n is its unit inward normal. Reflection
allows n_y >= 0.

We use the following classification. Every semicircle has A <= 0.650 B.
Moreover, A <= 0.500 B unless all of the following hold:

- rho - 0.04 < d <= rho;
- n_x > 0 and n_x > 0.12 n_y.

Call a semicircle satisfying both conditions a member of the second class.
At most eleven members of that class fit in the container. These facts
give the summed annular area bound below.

## Centers with d <= rho

The annulus requires x > 0 because d^2+1 < R^2-D. For any point of the
unit disk in the annulus, |q|^2 <= rho^2+1+2 rho x, so z=1-x lies in
[0,h]. The unit disk constraint gives |y| <= sqrt(2z-z^2). Because
(d+x)^2 <= (rho+x)^2, the inner annular boundary also requires

y^2 > 2R z-z^2-D >= alpha z-D,  where alpha = 2R-h.

For 0 <= z <= h, alpha z-D <= 2z-z^2. Consequently the area in the
full unit disk (before any diameter cut) satisfies

    A_full <= integral_0^h 2(sqrt(2z-z^2)
                              - sqrt(max(0,alpha z-D))) dz
           <= B [1 - 3h/20 - (2-h)^(3/2)/(sqrt(2) alpha)].

For the last step, sqrt(2z-z^2) <= sqrt(2z)(1-z/4) by concavity
of the square root. The integral of the subtracted square root is
(4/(3 alpha))[h(2-h)]^(3/2), since alpha h-D=h(2-h).

We have alpha < 5.42, 2-h > 1.856, and
1.856^3 > 2(5.42)^2(0.329)^2, an inequality of rationals. Thus
(2-h)^(3/2)/(sqrt(2) alpha) > 0.329. As 3h/20 > 0.021,
A_full < 0.650 B.

Two cases give stronger estimates.

1. For d <= d0 = rho-0.04, compare with the full disk centered at
   (d0,0). The annulus condition and x > 0 imply
   z < h0 = D0/(2d0), where D0 = D - R^2 + (d0+1)^2
   = 0.5 - 0.08R + 0.0016. Here D0 < 0.28256. In detail,
   |q|^2 <= d0^2+1+2d0x = (d0+1)^2-2d0z.
   Also h0/h < (0.28256/0.5)(1.738/1.698) < 0.58.
   Integrating the entire width 2 sqrt(2z) over [0,h0] gives
   A/B <= (h0/h)^(3/2) < 0.50 (since 0.58^3 < 0.50^2).
2. If n_x <= 0.12 n_y, the allowed points with x > 0 and y < 0 lie
   in a strip of vertical width at most 0.12x <= 0.12. The portion
   with y >= 0 occupies at most half the symmetric full disk patch.
   It follows that A <= 0.325 B + 0.12h. If n_y=0 in this case,
   n_x=-1 and there is no annular patch. Otherwise the strip bound
   follows directly by dividing the diameter inequality by n_y.
   Since h/B = 3/(4 sqrt(2h)), we have
   A/B < 0.325 + 0.09/sqrt(0.28) < 0.500.

## Centers with d > rho

Let a be the largest first coordinate of a unit direction allowed by
the diameter half-plane. Here 0 <= a < 1, since outward radial
unit directions would violate containment. The farthest point has
squared distance d^2+1+2da <= R^2. Any point in the annulus has
x <= a and z=a-x < D/(2d) < h. Subtracting from the farthest-point
bound yields

    x^2+y^2 > 1 - D + 2dz.

If a >= 0.6, the direction attaining a is a diameter endpoint. After
reflection the half-plane is y >= x sqrt(1-a^2)/a. Since x=a-z>0,
the width of the allowed unit disk section is at most

    sqrt(1-(a-z)^2) - (a-z)sqrt(1-a^2)/a
       <= sqrt(2z) + (4/3)z.

This follows from sqrt(u+v)-sqrt(u) <= sqrt(v) for u,v >= 0,
and sqrt(1-a^2)/a <= 4/3. The annular constraint gives a second
bound. Put Y=sqrt(1-x^2), k=D-2rho z >= 0. Because y >= 0,
the width is also bounded by Y-sqrt(max(0,Y^2-k)) <= sqrt(k).
Use the first width on 0 <= z <= h t0 and the second above h t0,
where t0=rho/(1+rho) is the point at which sqrt(2z) and sqrt(k)
are equal. Integrating gives

    A/B <= (1/2)sqrt(t0) + sqrt(h)t0^2/(2 sqrt(2))
        < 0.4005 + 0.38(0.411)/(2 sqrt(2)) < 0.46.

Here t0 < 0.641, sqrt(t0) < 0.801, and t0^2 < 0.411.

If a < 0.6, write x=s cos(t), y=s sin(t), where 0 <= s <= 1.
The annular condition relative to the farthest point implies

    1-s^2+2d(a-s cos(t)) < D,
    sqrt(1-D) < s <= 1,
    [a-(D-1+s^2)/(2d)]/s < cos(t) <= a.

The cosine interval lies in [-0.21,0.6] because d > 1.738 and
s > sqrt(1/2). Its width is at most (D-1+s^2)/(2ds), using a >= 0
and s <= 1. On that interval the inverse cosine has derivative
magnitude <= 1/0.8. The angular length is at most twice that
branchwise derivative bound times the cosine interval width.
Integrate this bound against s ds, retaining the cancellation of s:

    A <= [1/(0.8d)] integral_{sqrt(1/2)}^1 (s^2-1/2) ds
       = [1/(0.8d)] [1/(3 sqrt(2))-1/6].

Divide by B and use d > rho, obtaining

    A/B < [3 sqrt(rho)/(1.6 D^(3/2))] [1/(3 sqrt(2))-1/6]
        < 3(1.335)(0.07)/(1.6(0.3535)) < 0.50.

This proves the classification, including centers outside rho.

## A single inner circle bounds the number in the second class

Choose the origin-centered circle of radius r=sqrt(rho^2+1),
so 2 < r < 2.043. For a member of the second class, consider angular
coordinates theta relative to its center direction. The unit disk
includes the arcs |theta| <= beta on this circle, where

    cos(beta) = (r^2+d^2-1)/(2rd)
              = rho/r + (rho-d)^2/(2rd).

The entire arc has x = r cos(theta)-d >= 0, since at its endpoints
x=(rho^2-d^2)/(2d) >= 0. Estimate

    cos(beta) < 0.872 + 0.04^2/(2(2)(1.698)) < 0.87224.

The first bound uses rho/r < 0.872, equivalent at rho=1.78 to
1.78^2 < 0.872^2(1+1.78^2). A lower alternating Taylor bound
at 0.51 gives cos(0.51) >= 1-0.51^2/2+0.51^4/24-0.51^6/720
> 0.87224, so beta > 0.51.

All of the arc 0 <= theta <= beta is inside the half disk, because
x,y >= 0 there and n_x>0, n_y>=0. It also contains the opposite arc
-0.0145 <= theta <= 0. Indeed, with delta=0.0145,

    x >= r cos(delta)-d >= 1/(r+rho)-r delta^2/2
      > 1/(2.043+1.78)-2.043 delta^2/2 > 0.2607,
    |y| <= r delta < 2.043 delta < 0.12(0.2607).

Thus n_x x + n_y y >= 0 even on this opposite arc, using
n_x > 0.12 n_y. These arcs have total angular length greater than
0.5245 radians per member of the second class. Their interiors
are in the interiors of the semicircles except for finitely many
boundary intersections; the circle neither coincides with a unit
arc nor with a line. Disjoint semicircle interiors therefore imply
disjoint angular portions up to measure zero. Twelve such members
would use angular measure greater than 12(0.5245)=6.294 > 2 pi,
using pi < 22/7. At most eleven are possible.

## Radius inequality and conservative estimates

The entire union has area 15 pi/2. Its area in the inner disk is at
most pi(R^2-D), and in the annulus it is at most the sum of the
member patches. By the classification and occupancy bound,

    15 pi/2 <= pi(R^2-D) + [11(0.650)+4(0.500)]B
             = pi(R^2-D) + 9.15B.

Substitute D=1/2 to obtain the monotone lower bound

    R^2 >= 8 - (6.1/pi) [0.5/(R-1)]^(3/2).

Using 6.1/pi < 1.943 (pi > 3.14) and the starting radius bound,
we successively obtain the following strict estimates. Every
arithmetic comparison uses only terminating decimals.

| Input lower bound on R | Upper bound on 0.5/(R-1) | Upper bound on its square root | Lower bound on R^2 | New lower bound on R |
| --- | --- | --- | --- | --- |
| 2.738 | 0.288 | 0.537 | 7.6995 | 2.7747 |
| 2.7747 | 0.282 | 0.5311 | 7.70899 | 2.7765 |
| 2.7765 | 0.2815 | 0.5306 | 7.70978 | 2.7766 |

For example, the last row follows from 1.7765(0.2815)>0.5,
0.5306^2>0.2815, 1.943(0.2815)(0.5306)<0.29022,
and 2.7766^2<7.70978. The other rows follow in the same manner.
This establishes R > 2.7766 without optimization or numerical
search. The improvement is 0.0058 over the previous stated strict
lower bound of 2.7708.

## Extension to idealized polygon scoring

The same eleven-member limit holds if pairwise intersections are allowed
up to 10^-6 for inscribed 4096-vertex semicircle polygons. Work with
the containing radius R for the actual semicircles, as in the preceding
argument. Each polygon contains the intersection of its diameter
half-plane with a concentric disk of radius 1-10^-7. In fact its curved
edges are chords of central angle pi/4095, and their supporting lines
are at distance cos(pi/8190) > 1-10^-7 from the unit disk center by
cos(w) >= 1-w^2/2 and pi < 22/7.

For every member of the second class and every origin-centered circle
of radius u in [r,r+0.002], the associated polygon contains the fixed
arc -0.0152 <= theta <= 0.510, measured relative to its center
direction. Here is a verification. Put

    C(u) = (u^2+d^2-1)/(2ud).

At u=r this is the cosine threshold above, so C(r)<0.87224.
On this interval 2 < u < 2.045, d > 1.698, and

    C'(u) = (u^2-d^2+1)/(2du^2)
          < (2.045^2-1.698^2+1)/(2(1.698)(2)^2) < 0.17.

The angular threshold for a disk of radius 1-10^-7 increases from
C(u) by [1-(1-10^-7)^2]/(2ud)<3*10^-8. Thus that threshold is
less than 0.87224+0.17(0.002)+3*10^-8 < 0.872581. The same Taylor
lower bound for cos(0.510) gives cos(0.510)>0.872581. Hence both
parts of the specified arc are in the smaller disk. For the positive
part x=u cos(theta)-d >= r cos(theta)-d >= 0, because theta<=0.510<beta.
For the negative part,

    x >= r cos(0.0152)-d
      > 1/(2.043+1.78)-2.043(0.0152)^2/2 > 0.2607,
    |y| < 2.045(0.0152) < 0.12(0.2607).

Both parts satisfy the diameter half-plane, so are contained in the polygon.

Suppose twelve members of the second class existed. At each radius u
in the specified interval, these twelve polygon arcs together have
angular measure, counting multiplicity, at least 12(0.5252)=6.3024.
At any angle let m be the number of polygons present. The number of
pairwise intersections present is m(m-1)/2, at least m-1, so its
integral over angles is at least 6.3024-2pi > 0.01668, using pi<22/7.
Integrating in polar coordinates over the radial interval gives a sum of
polygon pairwise intersection areas exceeding

    2(0.002)(0.01668) = 0.00006672 > 66*10^-6,

which contradicts the tolerance for the 66 pairs among these twelve
polygons. Thus the eleven-member bound applies to this idealized model.

The union-area estimate in `paper/annulus.tex` gives U/pi>7.499965:
each polygon has area (4095/2) sin(pi/4095) and the sum of the 105
pairwise overlap areas is at most 105*10^-6. The first two terms of
inclusion-exclusion and sin(w) >= w-w^3/6 give

    U/pi >= 7.5 - 7.5 pi^2/(6*4095^2) - 105*10^-6/pi
         > 7.5 - 0.000000782 - 0.00003344 > 7.499965,

using pi^2<10 and pi>3.14. Substituting the lower union area into
the last radius inequality replaces 8 by 7.999965.
Subtract 0.000035 from the displayed lower estimates on R^2. The
three bounds still imply R>2.7747, R>2.7765, and R>2.7766, since

    7.6995  - 0.000035 > 2.7747^2,
    7.70899 - 0.000035 > 2.7765^2,
    7.70978 - 0.000035 > 2.77661^2.

Under exact geometric tests R can be taken to be the reported radius
plus the 10^-9 containment tolerance, because the containment test
uses the analytical farthest point of each semicircle. The last
bound R>2.77661 therefore also implies a reported radius greater
than 2.7766 under that idealized scoring model. The proof does not
certify errors in any floating-point implementation of the tests.
