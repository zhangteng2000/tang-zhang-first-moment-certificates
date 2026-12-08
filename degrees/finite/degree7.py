"""Exact arithmetic for the two phase bounds and the kernel in the degree-seven proof."""
from fractions import Fraction as Q
from math import comb


def bernstein(f, left, right, degree):
    """Recover Bernstein coordinates from degree+1 distinct interior values over Q."""
    matrix = []
    for i in range(degree + 1):
        t = Q(i + 1, degree + 2)
        row = [comb(degree, k) * t**k * (1-t)**(degree-k) for k in range(degree + 1)]
        matrix.append(row + [f(left + (right-left)*t)])
    for k in range(degree + 1):
        pivot = next(i for i in range(k, degree + 1) if matrix[i][k])
        matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
        matrix[k] = [v / matrix[k][k] for v in matrix[k]]
        for i in range(degree + 1):
            if i != k:
                factor = matrix[i][k]
                matrix[i] = [x - factor*y for x, y in zip(matrix[i], matrix[k])]
    return [row[-1] for row in matrix]


def integral(a):
    h = 1-a*a
    return sum(Q(comb(6,j),j+1) * a**(6-j) * h**j for j in range(7))


def phase_losses(d):
    a, h = 1-d, d*(2-d)
    I = integral(a)
    B = sum(Q(comb(6,j),5*(j+1)) * a**(6-j) * h**j * (1+Q(j-2,3))
            for j in range(2,7))
    A = d/(1+6*d) * sum(Q(comb(6,j)*j,j+1) * a**(6-j) * h**j/(1+a)**(j-1)
                         for j in range(1,7))
    return (210*(1+B/2-I)/(d**3*(2-d)),
            35*(1+6*d)*(1+3*A/5-I)/(d**2*(2-d)))


def kernel_gap(a):
    b = (1-a)*(1+a/5)
    B = max(b, a*(a+5)/12)
    c_squared = [Q(1,25), Q(1,20), Q(81,400), Q(1296,3125), Q(1)]
    weights = [Q(x,100) for x in [10,16,21,24,29]]
    upper = sum(c_squared[j] * comb(k+2,j+2)**2 * b**(k-j) * B**j / (comb(k,j)*weights[k])
                for k in range(5) for j in range(k+1))
    return Q(36,25) - a**4 * upper


def verify():
    expected_phase = ([35,700,-448,-372,132,246,-67,-62,23],
                      [28,-245,595,322,-279,-528,145,320,-75,-85,30])
    # After clearing the denominators (h=d(2-d)), both identities have degree at most 14.
    for i in range(1,17):
        d = Q(i,45)
        values = tuple(sum(c*d**j for j,c in enumerate(row)) for row in expected_phase)
        if phase_losses(d) != values:
            raise ArithmeticError(f'phase polynomial identity at d={d}')
    minima = []
    for row in expected_phase:
        coefficients = bernstein(lambda d: sum(c*d**j for j,c in enumerate(row)),
                                 Q(0), Q(2,5), len(row)-1)
        minima.append(min(coefficients))
    if minima != [Q(35),Q(331021,196875)] or 1-integral(Q(3,5)) != Q(124704,1708984375):
        raise ArithmeticError('phase certificate or integral at a=3/5')
    print('phase minima:', *minima)
    ranges = [(Q(3,5), Q(12,17), [135,133,134,138,144,152,162,175,189,205,224,243,265]),
              (Q(12,17), Q(1), [265,234,209,191,179,172,169,170,174,181,189,199,211])]
    for left, right, expected in ranges:
        coeffs = bernstein(kernel_gap, left, right, 12)
        floors = [(1000*c)//1 for c in coeffs]
        if floors != expected or min(coeffs) <= 0:
            raise ArithmeticError(f'kernel certificate on [{left},{right}]')
        print(f'kernel [{left},{right}]:', *floors)
if __name__ == '__main__':
    verify()
