"""Exact Stokes drag certificates in bounds.md. Run with python-flint."""
from math import comb, lcm
from flint import fmpq as Q, fmpq_poly as Poly

# q(x) = shrink * (sum a_j cos(jx) + sum b_j sin(jx)) / 10**10.
A_NUM = [
    8298482454, 2536811022, -105181494, -163194944, 122744776, 101909918,
    -39240480, -56554252, 15452592, 38013036, -3145085, -26264331,
    -2907215, 18194671, 5796308, -12197513, -6679349, 7040054, 2501942,
]
B_NUM = [
    1424263358, 521919530, -52503358, -77065299, 45515992, 50680891,
    -14943551, -30523185, 4802371, 20887727, 639789, -14444218,
    -3272177, 9890201, 4401387, -6207811, -3195026, 6704912,
]
SHRINK = Q(999999, 10**6)
R = Q(5958624352, 10**10)
LOW = Q(1003603, 100000)
HIGH = Q(10392745, 1000000)

# H_NUM / 10**9 starts at harmonic 1. In row j of MOMENTS, cosine
# and sine coefficients / 10**8 both start at harmonic j+1 (j >= 1).
H_NUM = [301226735, -2474141, -583304, -274907, -129842, 13658, 68992, 7621, -43521, 13639, 14866, -19035, 11444, -3628]
MOMENTS = [
    (
        [-8939458, 16174840, -20142051, 21703697, -22683318, 22520440, -22475075, 23723954, -24067652, 21082257, -15311059, 9044519, -4028492, 898256, 393399, -364982, -34641, 55202, 54956],
        [681053, 630212, -1542214, 2177665, -2385076, 2608063, -2581982, 2463690, -2604617, 2753245, -2506307, 1874437, -1122450, 459332, -11770, -124827, 16638, 33510, 16367],
    ),
    (
        [-8818260, 30843513, -62382465, 106527662, -152472148, 219260329, -317466014, 398141807, -402989815, 327996313, -214972551, 108781557, -34909356, -534996, 6363543, -965829, -792084, -414291],
        [538142, -177217, -2661475, 5878960, -11585958, 15799228, -21092015, 32189402, -43842866, 47043265, -39710335, 26324931, -12459733, 2357943, 1592734, -666685, -348494, -118531],
    ),
    (
        [-12174372, 57106689, -166767991, 365097188, -839734631, 1665490427, -2490778493, 2830710993, -2529525619, 1810558178, -1018703935, 406845454, -72376261, -26130358, 13147101, 1900305, 617433],
        [801873, 412897, -3489052, 15457930, -25063343, 58861554, -148648925, 259591857, -321099998, 300415968, -217888064, 116504485, -35643970, -2722629, 5006637, 592779, 164503],
    ),
    (
        [-17518498, 81297679, -405309357, 1717586208, -4373827628, 7388722413, -9135025656, 8784311314, -6766432190, 4160346900, -1935762914, 573537341, -36869802, -35354446, 4651704, -219954],
        [97108, 1187816, -328502, -15383008, -57111041, 330771000, -720132646, 998378185, -1016328007, 796823686, -472108636, 186977437, -28926317, -9059992, 1742278, -77791],
    ),
    (
        [15274670, 315893047, -2086506672, 5931195226, -10651099274, 13895921214, -14115980413, 11546255736, -7646646697, 3992508440, -1520846819, 345826729, -15837448, -8651501, 1424124],
        [-1943990, -18479461, 68833745, 4866080, -377868854, 965943582, -1454288664, 1582100297, -1325204631, 856154074, -402000480, 115475292, -10319602, -2190514, 465602],
    ),
    (
        [-212197070, 1204492750, -3335134275, 6053211712, -8123527206, 8579861256, -7364971750, 5189866499, -2967473993, 1326568268, -431815944, 91046702, -10564834, 434964],
        [15230822, -45328349, 10217426, 184991779, -511687550, 811135388, -927551488, 820980772, -570576631, 303341336, -114997097, 27427390, -3497587, 154747],
    ),
]

u = Poly([0, 1])
v2 = 1 - u*u
T, S = [Poly([1]), u], [Poly(), Poly([1])]
for _ in range(2, 55):
    T.append(2*u*T[-1] - T[-2])
    S.append(2*u*S[-1] - S[-2])  # sin(jx) = sin(x) S[j](cos(x))


def require(condition, what):
    if not condition:
        raise ArithmeticError(what)


def positive(p, label):
    """Prove p>0 on [-1,1] by exact Bernstein subdivision."""
    d = p.degree()
    require(d >= 0, label)
    z = p(2*u-1)
    c = [z[i]/comb(d, i) for i in range(d+1)]
    den = lcm(*(int(t.q) for t in c))
    co = [int(t*den) for t in c]
    be = [sum(co[i]*comb(j, i) for i in range(j+1)) for j in range(d+1)]
    stack = [(be, 0)]
    leaves = depth = 0
    while stack:
        b, level = stack.pop()
        if min(b) > 0:
            leaves += 1
            depth = max(depth, level)
            continue
        require(b[0] > 0 and b[-1] > 0 and level < 30, label)
        left, right = [], []
        # de Casteljau at 1/2, scaling each child by 2**d.
        for k in range(d, -1, -1):
            left.append(b[0] << k)
            right.append(b[-1] << k)
            b = [a+t for a, t in zip(b, b[1:])]
        stack.extend(((left, level+1), (right[::-1], level+1)))
    print(label, 'positive, degree', d, 'pieces', leaves, 'max depth', depth)


def angular_mean(p):
    return sum(p[2*i]*Q(comb(2*i, i), 4**i)
               for i in range(p.degree()//2+1))


def real_pair_product(x, y):
    # (a,b) represents a(u) + sin(x) b(u), not a complex number.
    a, b = x
    c, d = y
    return a*c+v2*b*d, a*d+b*c


def cosine_transform(p, sine):
    # Decompose p into T_j or S_j by subtracting the leading term.
    table = S if sine else T
    ans = Poly()
    while p:
        i = p.degree()
        j = i+int(sine)
        term = table[j]*(p[i]/table[j][i])
        ans += Q((-1)**j, 1-4*j*j)*term
        p = p-term
    return ans


def lower():
    require(A_NUM[0] > sum(map(abs, A_NUM[1:]+B_NUM)), 'positive q')
    f = SHRINK/10**10
    a = sum(t*T[j] for j, t in enumerate(A_NUM))*f
    b = sum(t*S[j] for j, t in enumerate(B_NUM, 1))*f
    square = real_pair_product((a, b), (a, b))
    m = angular_mean(square[0])
    require(m == f*f*(A_NUM[0]**2+Q(sum(t*t for t in A_NUM[1:]+B_NUM), 2)),
            'Parseval')
    even, odd = real_pair_product(square, (a, b))
    E = cosine_transform(even, False)
    O = cosine_transform(odd, True)
    c11, c22 = (3+u)/4-E, (3-u)/4-R*R*E
    positive(c22, 'matrix entry 22')
    positive(c11*c22-v2*(Q(1, 4)-R*O)**2, 'determinant')
    require(256*m**3 > LOW**2 and LOW > 0, 'lower')
    print('D_* >', LOW)
    return m


def upper():
    h = 1+sum(Q(t, 10**9)*T[j] for j, t in enumerate(H_NUM, 1))
    rho = 1+sum(Q((1-4*j*j)*t, 10**9)*T[j] for j, t in enumerate(H_NUM, 1))
    require(sum(map(abs, H_NUM)) < 10**9, 'support')
    positive(rho-Q(17, 100), 'radius minus 0.17')
    area = angular_mean(h*rho)
    require(area > 0, 'area')
    P = {}
    for j, (x, y) in enumerate(MOMENTS, 1):
        P[j] = (sum(Q(t, 10**8)*T[k] for k, t in enumerate(x, j+1)),
                sum(Q(t, 10**8)*S[k] for k, t in enumerate(y, j+1)))
    geom = Poly([1])
    for _ in range(25):
        geom = 1+(1-h)*geom
    value = (3-u)*geom/4
    for i, (a, b) in P.items():
        value -= 2*(h**(2*i))*a/(2*i+1)
        for j, (c, d) in P.items():
            cov = Q(1, 2*i+2*j+1) - Q(1, (2*i+1)*(2*j+1))
            pair = ((3+u)*a*c+v2*(a*d+b*c+(3-u)*b*d))/4
            value -= 2*cov*(h**(2*i+2*j+1))*pair
    B = angular_mean(value)
    require(B > 0 and HIGH > 0 and area*B**2*HIGH**2 > 64, 'upper')
    print('area/pi =', area)
    print('D_* <', HIGH)
    return area, B


if __name__ == '__main__':
    lower()
    upper()
