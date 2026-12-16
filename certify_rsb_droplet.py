"""Offline finite-volume identities and seeded disorder diagnostics."""

import json
import os
from pathlib import Path
from itertools import product
from math import prod

for setting in ('OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[setting] = '1'

import numpy as np
import sympy as sp


def torus(side, dimension):
    vertices = list(product(range(side), repeat=dimension))
    edges = []
    for index, vertex in enumerate(vertices):
        for axis in range(dimension):
            target = list(vertex)
            target[axis] = (target[axis] + 1) % side
            edges.append((index, vertices.index(tuple(target)), axis, vertex[axis]))
    return edges


def frobenius_squared(matrix):
    return sum(value**2 for value in matrix)


def check_gibbs():
    edges = torus(3, 2)
    count = len(edges)
    states = [(1,) + tail for tail in product((-1, 1), repeat=8)]
    bonds = sp.Matrix([[state[left] * state[right] for left, right, *_ in edges]
                       for state in states])
    couplings = [(index * 7 + index // 3) % 5 - 2 for index in range(count)]
    sectors = []
    for seam in (-1, 0, 1, 2):
        signs = [1 - 2 * int(axis == 0 and layer == seam) for _, _, axis, layer in edges]
        observables = bonds * sp.diag(*signs)
        energies = observables * sp.Matrix(couplings)
        weights = sp.Matrix([2 ** int(value - min(energies)) for value in energies])
        total = sum(weights)
        means = observables.T * weights / total
        moment = observables.T * sp.diag(*weights) * observables / total
        covariance = moment - means * means.T
        sectors.append((total * sp.Integer(2) ** min(energies), means, covariance))
        if seam == -1:
            links = bonds * bonds.T / count
            mean_link = (weights.T * links * weights)[0] / total**2
            variance = (weights.T * links.multiply_elementwise(links) * weights)[0] / total**2 - mean_link**2
            assert count * mean_link == means.dot(means)
            assert count**2 * variance == frobenius_squared(covariance) + 2 * means.dot(covariance * means)
    assert sectors[1] == sectors[2] == sectors[3]
    assert sectors[0][0] != sectors[1][0]
    periodic, twisted = sectors[0][2], sectors[1][2]
    assert frobenius_squared(periodic - twisted) <= frobenius_squared(periodic) + frobenius_squared(twisted)
    assert round(float(variance), 15) == 0.116857217149625
    return {'variance': str(variance), 'decimal': round(float(variance), 15),
            'trace_product': str((periodic * twisted).trace())}


def check_spectrum():
    degrees = sp.symbols('degree:4', positive=True)
    masses = sp.symbols('mass:4', positive=True)
    moments = [sum(mass * degree**power for mass, degree in zip(masses, degrees))
               for power in range(3)]
    remainder = sum(masses[left] * masses[right] * (degrees[left] - degrees[right])**2
                    for left in range(4) for right in range(left))
    assert sp.expand(moments[0] * moments[2] - moments[1]**2 - remainder) == 0
    edges = torus(3, 3)
    loops = [[index for index, (source, _, axis, _) in enumerate(edges)
              if axis == 0 and source % 9 == row] for row in range(9)]
    for loop in loops:
        assert sorted(edges[index][3] for index in loop) == [0, 1, 2]
        assert {edges[index][0] for index in loop} == {edges[index][1] for index in loop}
    variables = sp.symbols('bond:81')
    leading = 2 * sum(prod(variables[index] for index in loop) for loop in loops)
    active = sorted(leading.free_symbols, key=str)

    def norm_squared(polynomial):
        terms = sp.Poly(polynomial, *active).terms()
        assert all(max(powers) <= 1 for powers, _ in terms)
        return sum(coefficient**2 for _, coefficient in terms)

    gradient = [leading.diff(variable) for variable in active]
    hessian = [component.diff(variable) for component in gradient for variable in active]
    values = [norm_squared(leading), sum(map(norm_squared, gradient)), sum(map(norm_squared, hessian))]
    assert values == [36, 108, 216]
    return {'winding_W_S_H': list(map(int, values)), 'four_mass_remainder_difference': 0}



def squared(array):
    return np.sum(array**2, axis=(-2, -1))


def close(actual, expected, tol=2e-10):
    np.testing.assert_allclose(actual, expected, atol=tol, rtol=tol)


class Box:
    def __init__(self, length, width):
        self.length = length
        self.size = length * width
        grid = np.arange(self.size).reshape(length, width)
        labels = (1 << grid) >> 1
        self.edges = np.concatenate([(labels ^ np.roll(labels, -1, axis)).ravel()
                                     for axis in (0, 1)])
        self.pairs = np.bitwise_xor.outer(labels.ravel(), labels.ravel()).ravel()
        delta = abs(np.indices(grid.shape).reshape(2, -1, 1) -
                    np.indices(grid.shape).reshape(2, 1, -1))
        self.dist = np.minimum(delta, np.array(grid.shape)[:, None, None] - delta).sum(0).ravel()
        configs = np.arange(1 << (self.size - 1))[:, None]
        spins = 1. - 2 * ((configs & labels.ravel()) != 0)
        self.bonds = np.concatenate([(spins * spins[:, np.roll(grid, -1, axis).ravel()])
                                     for axis in (0, 1)], axis=1)
        self.seams = np.ones((length, len(self.edges)))
        for layer in range(length):
            self.seams[layer, grid[layer]] = -1
        self.twist = self.seams[0]
        self.spins = spins

    def thermal(self, disorder, beta):
        scores = beta * (disorder @ self.bonds.T)
        peak = scores.max(axis=1)
        moments = np.exp(scores - peak[:, None])
        total = moments.sum(axis=1)
        logz = peak + np.log(total)
        moments /= total[:, None]
        stride = 1
        while stride < moments.shape[1]:
            blocks = moments.reshape(len(scores), -1, 2, stride)
            left, right = blocks[:, :, 0], blocks[:, :, 1]
            left[:], right[:] = left + right, left - right
            stride *= 2
        return logz / beta, moments

    @staticmethod
    def cov(moments, first, second):
        return (moments[:, np.bitwise_xor.outer(first, second)] -
                moments[:, first, None] * moments[:, None, second])

    def response(self, disorder, beta):
        free, moments = self.thermal(disorder, beta)
        other, twisted = self.thermal(disorder * self.twist, beta)
        gradient = moments[:, self.edges] - self.twist * twisted[:, self.edges]
        periodic = self.cov(moments, self.edges, self.edges)
        shifted = self.cov(twisted, self.edges, self.edges) * np.outer(self.twist, self.twist)
        assert np.all((periodic * shifted).sum((1, 2)) >= -1e-10)
        return free - other, gradient, beta * (periodic - shifted), moments, periodic

    def fixtures(self, disorder, beta):
        cost, grad, hess, moments, _ = self.response(disorder, beta)
        for seam in self.seams:
            moved = self.response(disorder * seam, beta)
            close(moved[0], -cost)
            close(moved[1] * seam, -grad)
            close(moved[2] * np.outer(seam, seam), -hess)
        for site in range(self.size):
            signs = np.ones(self.size)
            signs[site] = -1
            gauge = np.outer(signs, signs).ravel()
            incident = self.bonds[0] * self.bonds[1 << (site - 1)] if site else self.bonds[-1]
            _, changed = self.thermal(disorder * incident, beta)
            close(changed[:, self.pairs], gauge * moments[:, self.pairs])
        step = 1e-5
        offsets = step * np.eye(len(self.edges))
        plus, minus = [self.response(disorder + sign * offsets, beta) for sign in (1, -1)]
        close((plus[0] - minus[0]) / (2 * step), grad[0], 2e-8)
        close((plus[1] - minus[1]) / (2 * step), hess[0], 2e-8)
        close((plus[3] - minus[3])[:, self.pairs].T / (2 * step),
              beta * self.cov(moments, self.pairs, self.edges)[0], 2e-8)
        scores = beta * (self.bonds @ disorder[0])
        probs = np.exp(scores - scores.max())
        probs /= probs.sum()
        for family, samples, power in [(self.pairs, self.spins, 2), (self.edges, self.bonds, 1)]:
            replicas = (samples @ samples.T / samples.shape[1])**power
            variance = probs @ (replicas**2) @ probs - (probs @ replicas @ probs)**2
            mean = moments[0, family]
            covariance = self.cov(moments, family, family)[0]
            close(len(family)**2 * variance, squared(covariance) + 2 * mean @ covariance @ mean)
        rows = disorder[0, :self.size].reshape(self.length, -1)
        leading = 2 * rows.prod(0).sum()
        for small_beta in (.04, .01, .002):
            diff, derivative, second, *_ = self.response(disorder, small_beta)
            scale = small_beta**(self.length - 1)
            if small_beta == .002:
                close([diff[0]/scale, (disorder * derivative).sum()/scale,
                       disorder[0] @ second[0] @ disorder[0]/scale],
                      leading * np.array([1, self.length, self.length*(self.length-1)]), .001)
        return {'scaled_cost_at_0.002': rounded(diff[0]/scale), 'leading': rounded(leading)}

    def sharpness(self, disorder, beta):
        length = self.length
        rows = disorder[:, :self.size].reshape(len(disorder), length, -1)
        factors = 2 * rows.prod(axis=1)
        leading = factors.sum(axis=1)**2
        first = factors[:, None, :] / rows
        second = first[:, :, None, :] / rows[:, None, :, :]
        second[:, np.arange(length), np.arange(length), :] = 0
        polynomial = np.column_stack((leading, squared(first), (second**2).sum((1, 2, 3))))
        cost, grad, hess, *_ = self.response(disorder, beta)
        measured = np.column_stack((cost**2, (grad**2).sum(1), squared(hess)))
        exact = 4 * rows.shape[2] * np.array([1, length, length*(length-1)])
        return measured / beta**(2*length-2) - polynomial + exact

    def measure(self, disorder, beta):
        cost, grad, hess, moments, bonds = self.response(disorder, beta)
        sites = self.cov(moments, self.pairs, self.pairs)
        cross = self.cov(moments, self.pairs, self.edges)
        assert np.all(squared(cross) <= np.sqrt(squared(bonds)*squared(sites)) + 1e-9)
        count = len(self.edges)
        def variance(family):
            raw = moments[:, np.bitwise_xor.outer(family, family)]
            return (squared(raw) - np.sum(moments[:, family]**2, 1)**2) / len(family)**2
        area = (grad**2).sum(1)
        number = (disorder * grad).sum(1) - hess.trace(axis1=1, axis2=2)
        weighted = (moments[:, self.pairs]**2 @ self.dist) / self.size**2
        values = [cost**2, area, squared(hess), variance(self.edges), variance(self.pairs),
                  weighted, beta**2*squared(cross)/self.size**2, number**2, number*cost,
                  2*beta**2*squared(bonds), (grad[:, :self.size]**2).sum(1)]
        for center, radius in WINDOWS:
            inside = abs(cost - center) <= radius
            values.extend([area*inside, np.clip(cost-center, -radius, radius)*number,
                           THRESHOLD*count*(inside & (area >= THRESHOLD*count))])
        return np.array(values).T


WINDOWS = [(0., .25), (.35, .5)]
THRESHOLD = .05


def rounded(value):
    return round(float(value), 8)


def check(gap, equality=False):
    average = gap.mean()
    error = gap.std(ddof=1) / np.sqrt(len(gap))
    assert np.isfinite(gap).all()
    assert (abs(average) if equality else -average) <= 6 * error + 1e-10, (average, error)
    return {'estimate': rounded(average), 'paired_se': rounded(error)}


def run(length, beta, draws):
    box = Box(length, 3)
    seed = 6402 + length
    rng = np.random.default_rng(seed)
    count = len(box.edges)
    fixture = box.fixtures(rng.normal(size=(1, count)), beta)

    def batches(method, temperature, samples):
        assert samples % 64 == 0
        return np.vstack([method(rng.normal(size=(64, count)), temperature)
                          for _ in range(samples // 64)])

    samples = batches(box.measure, beta, draws)
    mass, slope, curve, link, site, weighted, mixed, number, pairing, cap, axial, *windows = samples.T
    names = 'W S H V U weighted mixed number_squared D_number covariance_cap S_parallel'.split()
    means = {name: rounded(sample.mean()) for name, sample in zip(names, samples.T)}
    upper = 2 * beta**2 * count**2 * link
    ratio = slope.mean()/mass.mean()
    scale = np.sqrt(site.mean()/link.mean())
    site_bound = beta**2 * count * (scale*link + site/scale)/2
    diagnostics = {
        'S-LW': check(slope-length*mass),
        'S_parallel-LW': check(axial-length*mass),
        'S-S_parallel': check(slope-axial),
        'surface-W': check(4*box.size/length-mass),
        'H-(L-1)S': check(curve-(length-1)*slope),
        'cap-H': check(cap-curve),
        'upper-cap': check(upper-cap),
        'upper-H': check(upper-curve),
        'S+H-S^2/W': check(curve+slope-2*ratio*slope+ratio**2*mass),
        'number_squared-S-H': check(number-slope-curve, True),
        'D_number-S': check(pairing-slope, True),
        'mixed-weighted': check(mixed-weighted),
        'site_bound-mixed': check(site_bound-mixed),
        'site_bound-weighted': check(site_bound-weighted),
    }
    localized = []
    for index, (center, radius) in enumerate(WINDOWS):
        local, clipped, event = windows[3*index:3*index+3]
        assert np.all(event <= local)
        root = np.sqrt((slope+curve).mean())
        bound = np.sqrt((slope+upper).mean())
        localized.append({
            'a': center, 'K': radius, 'u': THRESHOLD,
            'lhs': rounded(event.mean()/count), 'rhs': rounded(radius*bound/count),
            'clipped_ibp': check(local-clipped, True),
            'local_gap': check(radius*(root+(slope+curve)/root)/2-local),
            'eq2_gap': check((radius*(bound+(slope+upper)/bound)/2-event)/count),
        })
    sharpness = []
    for small_beta in (.04, .01):
        mass, slope, curve = batches(box.sharpness, small_beta, 4096).mean(axis=0)
        close([slope/mass, curve/slope], [length, length-1], .02 if small_beta == .04 else .001)
        sharpness.append({'beta': small_beta, 'draws': 4096, 'S/W': rounded(slope/mass),
                          'H/S': rounded(curve/slope)})
    return {'seed': seed, 'beta': beta, 'draws': draws, 'fixture': fixture, 'means': means,
            'diagnostics': diagnostics, 'windows': localized, 'controlled': sharpness,
            'eq3_rhs': rounded(site_bound.mean())}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without optimization: assertions are required')
    certificate = {'symbolic': check_spectrum(), 'rational_3x3': check_gibbs(),
                   '3x3': run(3, .65, 16384), '4x3': run(4, .85, 8192)}
    output = Path(__file__).resolve().parent / 'results' / 'certificate.json'
    output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(certificate, indent=2, sort_keys=True, allow_nan=False) + '\n',
                      encoding='utf-8')
    print('ALL CHECKS PASSED')


