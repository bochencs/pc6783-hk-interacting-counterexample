"""Independent numerical checks, not a proof of the spectral argument."""

from math import atan2, cos, hypot, isclose, pi, sin, sqrt
from random import Random


def check(actual, expected, tolerance=1e-11):
    if not isclose(actual, expected, rel_tol=tolerance, abs_tol=tolerance):
        raise AssertionError((actual, expected))


def radial(radius):
    return sin(pi * (radius - 1)) / sqrt(radius)


def amplitude(point):
    first, angle, second, _ = point
    return radial(first) * radial(second) * sin(angle / 2)


def phase(point):
    _, angle, _, azimuth = point
    return azimuth + (angle - sin(angle)) / 2


def state(left, right):
    return amplitude(left) * amplitude(right) * sin(phase(left) - phase(right))


def cartesian(point):
    first, angle, second, azimuth = point
    return [first * cos(angle), first * sin(angle),
            second * cos(azimuth), second * sin(azimuth)]


def polar(coords):
    first, second, third, fourth = coords
    return (hypot(first, second), atan2(second, first),
            hypot(third, fourth), atan2(fourth, third))


def laplacian(left, right):
    coords = cartesian(left) + cartesian(right)
    step = 0.001

    def shifted(axis, offset):
        moved = coords.copy()
        moved[axis] += offset * step
        return state(polar(moved[:4]), polar(moved[4:]))

    weights = [-1, 16, -30, 16, -1]
    return sum(weight * shifted(axis, offset) for axis in range(8)
               for offset, weight in enumerate(weights, -2)) / (12 * step**2)


def local_term(point):
    first, angle, second, _ = point
    return -2 * pi**2 - 0.75 / second**2 - ((1 - cos(angle)) / (2 * first))**2


def cosine_term(point):
    return sin(point[1]) / point[0]**2


def run():
    random = Random(6783)

    def sample():
        return (random.uniform(1.05, 1.95), random.uniform(0, 2 * pi),
                random.uniform(1.05, 1.95), random.uniform(0, 2 * pi))

    count = 32
    angles = [2 * pi * index / count for index in range(count)]
    radii = [1 + (index + 0.5) / count for index in range(count)]
    radial_mass = sum(radius * radial(radius)**2 for radius in radii) / count
    angle_mass = sum(sin(angle / 2)**2 for angle in angles) * 2 * pi / count
    mass = radial_mass**2 * angle_mass * 2 * pi
    check(mass, pi**2 / 2)
    for _ in range(100):
        left, right = sample(), sample()
        first, angle, second, azimuth = left
        value = state(left, right)
        check(value, -state(right, left))
        check(value, state((first, angle + 2 * pi, second, azimuth), right))
        check(state((first, 0, second, azimuth), right), 0)
        difference = phase(left) - phase(right)
        check(state((first, angle, second, azimuth - difference), right), 0)
        expected = (local_term(left) + local_term(right)) * value
        expected += ((cosine_term(left) - cosine_term(right)) * amplitude(left)
                     * amplitude(right) * cos(difference))
        check(laplacian(left, right), expected, 2e-7)
        integral = sum(state(left, (radius, other, 1.5, longitude))**2 * radius
                       for radius in radii for other in angles for longitude in angles)
        integral *= (2 * pi)**2 * radial_mass / (count**3 * radial(1.5)**2)
        check(2 * integral / (mass**2 / 2), 2 * amplitude(left)**2 / mass)
    print('Passed: exchange, periodicity, nodes, Cartesian Laplacian and density.')


if __name__ == '__main__':
    run()
