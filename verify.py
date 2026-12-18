"""Exact finite certificates for the carrying-simplex manuscript. No input files."""

from fractions import Fraction as Rat


ROWS = (
    (3, 1, Rat(180000001, 30012000), 15),
    (3, -1, Rat(180000001, 29988000), 15),
    (4, 1, Rat(2560000009, 640128000), 8),
    (4, -1, Rat(2560000009, 639872000), 8),
)

HEIGHT_FLOORS = {
    (3, 1): (15555, 113435, 30191, 5554),
    (3, -1): (15172, 113322, 30164, 5556),
    (4, 1): (8254, 103895, 16116, 4165),
    (4, -1): (8152, 103860, 16110, 4167),
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def dot(left, right):
    require(len(left) == len(right), 'dot product dimensions')
    return sum(first * second for first, second in zip(left, right))


def apply(matrix, vector):
    return [dot(row, vector) for row in matrix]


def product(values):
    result = 1
    for value in values:
        result *= value
    return result


def solve(matrix, target):
    size = len(target)
    require(size and len(matrix) == size and all(len(row) == size for row in matrix),
            'linear system dimensions')
    rows = [[Rat(value) for value in row] + [Rat(rhs)] for row, rhs in zip(matrix, target)]
    determinant = Rat(1)
    for col in range(size):
        pivot = rows[col][col]
        require(pivot != 0, 'nonzero elimination pivot')
        determinant *= pivot
        rows[col] = [value / pivot for value in rows[col]]
        for index, row in enumerate(rows):
            if index != col:
                rows[index] = [value - row[col] * factor for value, factor in zip(row, rows[col])]
    answer = [row[-1] for row in rows]
    require(apply(matrix, answer) == target, 'linear system residual')
    return answer, determinant


def positive_pivots(matrix):
    require(matrix and all(len(row) == len(matrix) for row in matrix), 'square form')
    require(matrix == [list(row) for row in zip(*matrix)], 'symmetric form')
    block = matrix
    while block:
        pivot = block[0][0]
        require(pivot > 0, 'strict positive pivot')
        block = [[entry - row[0] * first / pivot
                  for entry, first in zip(row[1:], block[0][1:])]
                 for row in block[1:]]


def check_system(perturbation, eps, point, normal=None):
    size = len(point)
    require(eps != 0 and size >= 3 and min(point) > 0, 'interior data')
    require(len(perturbation) == size and all(len(row) == size for row in perturbation),
            'interaction dimensions')
    bound = max(abs(entry) for row in perturbation for entry in row)
    delta = abs(eps) * bound
    require(0 < delta <= Rat(1, 100), 'regularity bound')
    require(48 / (1 - 11 * delta)**3 + 8 * (1 + delta) / (1 - 6 * delta)**4 < 80,
            'uniform Hessian error')
    matrix = [[1 + eps * entry for entry in row] for row in perturbation]
    require(min(map(min, matrix)) > 0, 'strict competition')
    require(apply(matrix, point) == [1] * size, 'equilibrium')
    if normal is not None:
        require(len(normal) == size and min(normal) > 0 and dot(normal, point) == 1,
                'positive normalized normal')
        weights = [height * coord for height, coord in zip(normal, point)]
        require([dot(weights, col) for col in zip(*matrix)] == normal, 'left eigenvector')
    return matrix, bound


def check_supports(matrix, point, normal, eps, shear):
    size = len(point)
    margins = []
    completed = []
    for mask in range(1, 1 << size):
        face = [index for index in range(size) if mask & (1 << index)]
        width = len(face)
        coupled = 0 in face and size - 1 in face
        restricted = shear if coupled else Rat(0)
        weights = [1 + restricted * (axis == size - 1) for axis in face]
        denominator = width + restricted + eps
        require(denominator > 0, 'support denominator')
        equilibrium = [weight / denominator for weight in weights]
        require(min(equilibrium) > 0, 'relative positivity')
        block = [[matrix[row][col] for col in face] for row in face]
        solution, determinant = solve(block, [1] * width)
        require(determinant == eps**(width - 1) * denominator, 'face determinant')
        require(solution == equilibrium, 'relative equilibrium')
        completed.append(tuple(face))
        if width == size:
            require(equilibrium == point, 'full support')
            continue
        height = dot([normal[axis] for axis in face], equilibrium) - 1
        require(eps * height < 0, 'every boundary equilibrium on expected side')
        require(-height / eps > Rat(13 if size == 3 else 17, 1000), 'boundary height margin')
        if size == 3:
            for axis in set(range(size)).difference(face):
                require(eps * (1 - dot([matrix[axis][col] for col in face], equilibrium)) > 0,
                        'shear invasion signs')
        if width > 1:
            gap = 1 - restricted * (width - 2) / (2 * width)
            margins.append(gap - 40 * width * abs(eps) * shear**2)
    require(len(set(completed)) == len(completed) == 2**size - 1, 'all nonempty supports')
    require(len(margins) == 2**size - size - 2, 'all positive-dimensional proper faces')
    require(min(margins) > Rat({3: 71, 4: 14}[size], 100), 'strict face margin')
    return len(margins)


def block_det(form):
    slow = sum(sum(row[:-1]) for row in form[:-1])
    cross = sum(form[-1][:-1])
    require(slow > 0 and cross == sum(row[-1] for row in form[:-1]), 'slow block')
    return slow * form[-1][-1] - cross**2


def check_jet(matrix, point, normal, rates, eps, shear, base, tuning):
    size = len(matrix)
    count = size - 2
    mass = size + shear
    slopes = normal[1:]
    require(rates == [1] * count + [1 + shear] and len(slopes) == len(rates), 'rates')
    require(base == mass + eps > 0 and min(base - eps * rate for rate in rates) > 0,
            'linear divisors')
    linear = [-1 / (base * (base - eps * rate)) for rate in rates]
    require([-base**2 * entry for entry in linear] == slopes, 'first jet of reciprocal')
    directions = [[Rat(index == axis) - coord * slope for index, coord in enumerate(point)]
                  for axis, slope in enumerate(slopes, 1)]
    images = [apply(matrix, vector) for vector in directions]
    force, curvature = [], []
    for row, rate in enumerate(rates):
        force.append([])
        curvature.append([])
        require(dot(normal, directions[row]) == 0, 'tangent basis')
        require([coord * value for coord, value in zip(point, images[row])] ==
                [eps * rate * value / base for value in directions[row]], 'transport rate')
        for col, other in enumerate(rates):
            divisor = base - eps * (rate + other)
            require(divisor > 0, 'quadratic divisor')
            radial = (eps * linear[row] * (row == col)
                      - (linear[row] + linear[col]) / 2) / divisor
            gauge = base**3 * linear[row] * linear[col] - base**2 * radial
            projected = sum(normal[axis] * (directions[row][axis] * images[col][axis]
                                            + directions[col][axis] * images[row][axis])
                            for axis in range(size)) / 2
            scale = eps * slopes[row] * slopes[col] / base
            expected = (base - eps * rate) * (row == col) - (rate + other) / 2
            require(projected == scale * expected, 'flow restriction')
            require(gauge * divisor == projected, 'transported surface form')
            force[-1].append(projected / scale)
            curvature[-1].append(gauge / scale)
    flow_test = 2 * size - (count + 4 * eps) * shear
    middle = mass - (1 + shear) * eps
    surface_test = flow_test * middle**2 + count * (2 + shear) * shear**2 * eps**2
    require(flow_test == -tuning * eps**2 < 0 < surface_test, 'separated tests')
    factor = count * (2 + shear) / 4
    denominator = (mass - eps) * (mass - (1 + 2 * shear) * eps) * middle**2
    require(block_det(force) == factor * flow_test < 0, 'indefinite forcing')
    require(block_det(curvature) == factor * surface_test / denominator > 0, 'jet determinant')
    positive_pivots(curvature)
    if size == 3:
        first, second, third = [1 / value for value in normal]
        basis = [[first, -second, 0], [0, second, -third]]
        projected = scaled_forcing(matrix, normal, basis, eps)
        off = -second + shear * first / 2
        require(projected == [[first + second, off], [off, second + third]],
                'author-text reduced forcing basis')
        reduced = 4 * (first + second) * (second + third) - (2 * second - shear * first)**2
        require(reduced < 0, 'three-dimensional reduced forcing determinant')


def check_vertex(matrix, eps, shear):
    size = len(matrix)
    count = size - 2
    vertex, special = (size - 1, 0) if eps > 0 else (0, size - 1)
    axes = list(range(1, size - 1)) + [special]
    pivot = matrix[vertex][vertex]
    entries = [matrix[vertex][axis] for axis in axes]
    invaders = [pivot - matrix[axis][vertex] for axis in axes]
    require(min(invaders) + pivot > 0, 'vertex linear divisors')
    slopes = [pivot * entry / (pivot + rate) for entry, rate in zip(entries, invaders)]
    scaled = []
    for row, axis in enumerate(axes):
        scaled.append([])
        for col, other in enumerate(axes):
            divisor = pivot + invaders[row] + invaders[col]
            require(divisor > 0, 'vertex transport divisor')
            numerator = (slopes[row] * (matrix[axis][other] - slopes[col])
                         + slopes[col] * (matrix[other][axis] - slopes[row]))
            scaled[-1].append(pivot * numerator / (2 * divisor * eps * slopes[row] * slopes[col]))
    ordinary = 1 + 2 * eps
    common = 1 + 3 * eps
    if eps > 0:
        corner = 1 - eps * shear
        polynomial = 4 * (count + ordinary) * pivot * corner - count * (2 + shear)
        expected = count * (2 + shear) * polynomial / (4 * corner**2 * common**2)
    else:
        middle = common + eps * shear
        extreme = common + 2 * eps * shear
        polynomial = (4 * (count + ordinary) * pivot * middle**2
                      - count * (2 + shear) * common * extreme)
        expected = count * (2 + shear) * polynomial / (4 * common * extreme * middle**2)
    require(block_det(scaled) == expected < 0, 'vertex saddle and shape polynomial')


def combine(*terms):
    result = {}
    for scale, polynomial in terms:
        for powers, value in polynomial.items():
            result[powers] = result.get(powers, 0) + scale * value
    return {powers: value for powers, value in result.items() if value}


def multiply(left, right):
    result = {}
    for powers, value in left.items():
        for shift, factor in right.items():
            require(len(powers) == len(shift), 'polynomial dimensions')
            key = tuple(first + second for first, second in zip(powers, shift))
            result[key] = result.get(key, 0) + value * factor
    return result


def derivative(polynomial, axis):
    result = {}
    for powers, value in polynomial.items():
        if powers[axis]:
            key = list(powers)
            key[axis] -= 1
            result[tuple(key)] = value * powers[axis]
    return result


def evaluate(polynomial, point):
    if not point:
        return polynomial.get((), Rat(0))
    groups = {}
    for powers, value in polynomial.items():
        groups.setdefault(powers[0], {})[powers[1:]] = value
    result = Rat(0)
    for power in range(max(groups, default=-1), -1, -1):
        result = result * point[0] + evaluate(groups.get(power, {}), point[1:])
    return result


def check_barrier(poly, degree, current, point, partial, count, eps, rate, base):
    damping = {(0, 0): base, (1, 0): count, (0, 1): 1}
    slow_field = {(1, 0): -eps, (2, 0): -eps}
    fast_field = {(0, 1): -eps * rate, (0, 2): -eps}
    residual = combine((1, multiply(damping, poly)), (-1, {(0, 0): 1}),
                       (1, multiply(slow_field, derivative(poly, 0))),
                       (1, multiply(fast_field, derivative(poly, 1))))
    top = {}
    for left, value in enumerate(current):
        right = degree - left
        for key, factor in (((left + 1, right), count - eps * left),
                            ((left, right + 1), 1 - eps * right)):
            top[key] = top.get(key, 0) + (-1)**degree * factor * value
    require(residual == top and len(top) == degree + 2 and
            all((-1)**degree * value > 0 for value in top.values()),
            'barrier differential residual')
    require(evaluate(poly, point) == partial, 'barrier evaluation')


def barriers(count, eps, rates, base, slopes, slow, fast):
    require(len(slopes) == count + 1 == len(rates) and slow > 0 and fast >= 0,
            'ratio chart data')
    plane = base + count * slopes[0] * slow + slopes[-1] * fast
    require(plane > 0 and min(rates) > 0, 'positive plane multiplier and ray')
    previous = [1 / base]
    partial = previous[0]
    poly = {(0, 0): partial}
    for degree in range(1, 23):
        current = []
        for left in range(degree + 1):
            right = degree - left
            divisor = base - eps * (left + rates[-1] * right)
            require(divisor > 0, 'barrier divisor')
            value = Rat(0)
            if left:
                value += (count - eps * (left - 1)) * previous[left - 1]
            if right:
                value += (1 - eps * (right - 1)) * previous[left]
            require(value > 0 and count > eps * left and 1 > eps * right,
                    'strict residual coefficient')
            current.append(value / divisor)
            poly[left, right] = (-1)**degree * current[-1]
        partial += (-1)**degree * sum(value * slow**left * fast**(degree - left)
                                     for left, value in enumerate(current))
        if degree in (21, 22):
            check_barrier(poly, degree, current, (slow, fast), partial,
                          count, eps, rates[-1], base)
        if degree == 21:
            lower = plane * partial - 1
        previous = current
    upper = plane * partial - 1
    require(lower < upper, 'ordered barriers')
    return lower, upper


def check_facet_series(count, eps, coord, radial, polynomial, error):
    one = {(0,): 1}
    variable = {(1,): 1}
    rest = combine((1, one), (-1, variable))
    quadratic = combine((Rat(1, count), multiply(rest, rest)), (1, multiply(variable, variable)))
    field = multiply(variable, combine((1, quadratic), (-1, variable)))

    def transport(poly):
        return combine((1, multiply(quadratic, poly)), (1, multiply(field, derivative(poly, 0))))

    picard = one
    for step in range(7):
        picard = combine((1, one), (-eps, transport(picard)))
    residual = combine((1, picard), (eps, transport(picard)), (-1, one))
    expected = {(power,): -eps**8 * value for power, value in enumerate(polynomial) if value}
    require(residual == expected, 'facet differential residual')
    require(evaluate(picard, (coord,)) == radial, 'facet series evaluation')
    require(sum(map(abs, residual.values())) / (1 - abs(eps)) == error, 'facet residual bound')
    uniform = Rat(1, count + 1)
    require(abs(evaluate(picard, (uniform,)) - 1 / (1 + eps * uniform)) <= error,
            'stationary facet radius')


def facet_crossing(size, eps, slopes):
    count = size - 2
    last = Rat(2, size) * (1 - count * eps / size**2)
    ray = [(1 - last) / (count * slopes[0])] * count + [last / slopes[-1]]
    require(min(ray) > 0 and dot(slopes, ray) == 1, 'relative interior of first facet')
    coord = ray[-1] / sum(ray)
    multiplier = 1 / sum(ray)
    polynomial = [Rat(1)]
    radial = Rat(0)
    for order in range(8):
        radial += (-eps)**order * sum(value * coord**power for power, value in enumerate(polynomial))
        next_poly = [Rat(0)] * (len(polynomial) + 2)
        for power, value in enumerate(polynomial):
            factor = (power + 1) * value / count
            next_poly[power] += factor
            next_poly[power + 1] -= 2 * factor + power * value
            next_poly[power + 2] += (count + 1) * factor
        polynomial = next_poly
    error = abs(eps)**8 * sum(map(abs, polynomial)) / (1 - abs(eps))
    check_facet_series(count, eps, coord, radial, polynomial, error)
    require(coord != Rat(1, size - 1), 'crossing ray is not the facet equilibrium')
    height = multiplier * radial - 1
    require(eps * height > abs(eps) * multiplier * error > 0, 'wrong side on first facet')
    return [0] + ray, (height - multiplier * error, height + multiplier * error)


def full_section(perturbation, denominator, eps, normal, rays):
    size = len(normal)
    axes = range(size)
    scaled = [[entry * denominator for entry in row] for row in perturbation]
    require(all(Rat(value).denominator == 1 for row in scaled for value in row),
            'integral polynomial scaling')
    matrix = [[int(value) for value in row] for row in scaled]
    step = eps / denominator
    delta = abs(step) * max(abs(value) for row in matrix for value in row)
    require(0 < delta <= Rat(1, 100), 'full-section damping')
    points = [[Rat(value) / sum(ray) for value in ray] for ray in rays]
    require(all(len(point) == size and sum(point) == 1 and min(point) >= 0 for point in points),
            'full-section directions')
    powers = [[[coord**degree for degree in range(21)] for coord in point] for point in points]
    polynomial = {(0,) * size: 1}
    radii = [Rat(0)] * len(points)
    for level in range(11):
        following = {}
        for exponent, value in polynomial.items():
            require(sum(exponent) == 2 * level, 'homogeneous polynomial degree')
            for index, table in enumerate(powers):
                monomial = product(table[axis][exponent[axis]] for axis in axes)
                radii[index] += (-step)**level * value * monomial
            linear = [dot(exponent, column) for column in zip(*matrix)]
            for row in axes:
                for col in axes:
                    key = list(exponent)
                    key[row] += 1
                    key[col] += 1
                    factor = (2 * level + 1) * matrix[row][col] - linear[col]
                    key = tuple(key)
                    following[key] = following.get(key, 0) + value * factor
        polynomial = following
    factorials = [product(range(1, degree + 1)) for degree in range(23)]
    bound = max(abs(value) * product(factorials[power] for power in exponent)
                for exponent, value in polynomial.items())
    error = abs(step)**11 * bound / factorials[22] / (1 - delta)
    return [(dot(normal, point) * radius - 1, dot(normal, point) * error)
            for point, radius in zip(points, radii)]


def check_shear_heights(perturbation, normal, shear, size, sign, eps, slow, fast,
                        facet, intervals):
    rays = [[1] + [1 + slow] * (size - 2) + [1 + shear + shift] for shift in (fast, 0)]
    rays.extend([facet, [0] + [1] * (size - 1)])
    boxes = full_section(perturbation, shear.denominator, eps, normal, rays)
    floors = HEIGHT_FLOORS[size, sign]
    require(len(boxes) == len(floors) == 4 and len(intervals) == 3, 'height coverage')
    for index, (center, error) in enumerate(boxes):
        require(0 < error < Rat(12, 10**31), 'full-section precision')
        scaled = (-1)**index * sign * center
        scale = 10**(21, 12, 18, 9)[index]
        require(floors[index] < scale * (scaled - error) < scale * (scaled + error)
                < floors[index] + 1, 'full-section height interval')
        if index < 3:
            lower, upper = intervals[index]
            require(lower < center + error and center - error < upper, 'chart overlap')
        else:
            equilibrium = sum(normal[1:]) / (size - 1 + eps) - 1
            require(eps * equilibrium < 0 and abs(center - equilibrium) <= error,
                    'uniform facet negative control')


def verify_shear(size, sign, shear, floor):
    count = size - 2
    eps = Rat(sign, 10000)
    tuning = Rat(15 * (size - 1), size**2)
    require(Rat(4 * (size - 1), size**2) < tuning < Rat(16 * (size - 1), size**2),
            'limiting window')
    require(shear == (2 * size + tuning * eps**2) / (count + 4 * eps) > 1, 'exact shear')
    perturbation = [[Rat(row == col) - shear * (row == size - 1 and col == 0)
                     for col in range(size)] for row in range(size)]
    base = size + shear + eps
    rates = [Rat(1)] * count + [1 + shear]
    point = [weight / base for weight in [1] + rates]
    slopes = [base / (base - eps * rate) for rate in rates]
    normal = [base - dot(slopes, rates)] + slopes
    matrix, bound = check_system(perturbation, eps, point, normal)
    require(bound == shear, 'shear error scale')
    total = check_supports(matrix, point, normal, eps, shear)
    check_jet(matrix, point, normal, rates, eps, shear, base, tuning)
    check_vertex(matrix, eps, shear)
    facet, facet_bounds = facet_crossing(size, eps, slopes)
    slow = Rat(size, 9 * count)
    fast = 2 * slow * slopes[0] / slopes[-1] * (1 - Rat(19, 10 * size) * eps)
    require(fast > 0, 'positive test displacement')
    bounds = barriers(count, eps, rates, base, slopes, slow, fast)
    lower, upper = sorted(10**6 * value / eps**3 for value in bounds)
    require(floor < lower < upper < floor + 1, 'strict interior crossing interval')
    control = barriers(count, eps, rates, base, slopes, slow, Rat(0))
    require(all(eps * value < 0 for value in control), 'opposite interior height')
    check_shear_heights(perturbation, normal, shear, size, sign, eps, slow, fast,
                        facet, [bounds, control, facet_bounds])
    shape = 'convex' if sign > 0 else 'concave'
    print(f'PASS shear n={size} eps={eps} d={shear}: {total} strict {shape} faces; '
          f'jets, equilibria, facet and both rays; 10^6 H/eps^3 in ({floor},{floor + 1})')
    return size, sign


def check_direction(perturbation, eps, bound, vector, expected):
    value = dot(vector, apply(perturbation, vector))
    require(sum(vector) == 0 and value == expected, 'sum-zero quadratic value')
    require(2 * abs(value) > 80 * abs(eps) * bound**2 * sum(map(abs, vector))**2,
            'strict directional curvature')


def scaled_forcing(matrix, normal, basis, eps):
    images = [apply(matrix, vector) for vector in basis]
    raw = [[dot([weight * coord for weight, coord in zip(normal, vector)], image)
            for image in images] for vector in basis]
    return [[(raw[row][col] + raw[col][row]) / (2 * eps) for col in range(len(basis))]
            for row in range(len(basis))]


def example_jet(matrix, point, eps):
    jacobian = [[coord * entry for entry in row] for coord, row in zip(point, matrix)]
    equations = [[jacobian[col][row] - (row == col) for col in range(3)] for row in (1, 2)]
    normal, _ = solve(equations + [point], [0, 0, 1])
    require(min(normal) > 0 and apply(list(zip(*jacobian)), normal) == normal,
            'Example 5 normalized normal')
    basis = [[Rat(axis == index) - coord * normal[axis] for index, coord in enumerate(point)]
             for axis in (1, 2)]
    force = scaled_forcing(matrix, normal, basis, eps)
    require(force[0][0] * force[1][1] < force[0][1]**2, 'Example 5 indefinite forcing')
    images = [apply(matrix, vector) for vector in basis]
    columns = [[point[index] * (image[0] - image[index]) for index in (1, 2)] for image in images]
    for column, vector in zip(columns, basis):
        require(apply(list(zip(*basis)), column) == [-value for value in apply(jacobian, vector)],
                'Example 5 tangent motion')
    (first, lower), (upper, second) = columns
    transport = [[1 + 2 * first, 2 * lower, 0],
                 [upper, 1 + first + second, lower],
                 [0, 2 * upper, 1 + 2 * second]]
    solution, _ = solve(transport, [force[0][0], force[0][1], force[1][1]])
    left, mixed, right = solution
    require(left > 0, 'Example 5 leading pivot')
    return normal, left, right - mixed**2 / left


def verify_example_five(sign):
    eps = Rat(sign, 10**6)
    perturbation = [[0, -1, -20], [-20, 0, -1], [-20, -1, 0]]
    point = [1 / (3 - 21 * eps)] * 3
    matrix, bound = check_system(perturbation, eps, point)
    for vector, expected in (([1, -1, 0], 21), ([1, 0, -1], 40), ([0, 1, -1], 2),
                             ([-1, 4, -3], -12)):
        check_direction(perturbation, eps, bound, vector, expected)
    require(example_jet(matrix, point, eps)[2] < 0, 'Example 5 saddle')
    print(f'PASS Example 5 specialization t={eps}: strict edges, indefinite local jet')
    return 'saddle', sign


def verify_strong_five(sign):
    eps = Rat(sign, 20000)
    tuning = Rat(2716, 195)
    perturbation = [[0, -1, -tuning], [-tuning, 0, -1], [-tuning, -1, 0]]
    point = [1 / (3 - (1 + tuning) * eps)] * 3
    matrix, bound = check_system(perturbation, eps, point)
    require(solve(matrix, [1] * 3)[0] == point, 'unique Example 5 equilibrium')
    require(320 * abs(eps) * bound**2 < Rat(3104, 1000), 'Example 5 edge error')
    for vector, expected in (([1, -1, 0], 1 + tuning), ([1, 0, -1], 2 * tuning), ([0, 1, -1], 2)):
        check_direction(perturbation, eps, bound, vector, expected)
    normal, first, second = example_jet(matrix, point, eps)
    require(first > Rat(66, 100) and second > Rat(3, 10**7), 'Example 5 definite jet')
    supports = []
    for mask in range(1, 7):
        face = [axis for axis in range(3) if mask & (1 << axis)]
        block = [[matrix[row][col] for col in face] for row in face]
        equilibrium, _ = solve(block, [1] * len(face))
        height = dot([normal[axis] for axis in face], equilibrium) - 1
        require(min(equilibrium) > 0 and -height / eps > Rat(16, 100),
                'Example 5 boundary equilibrium')
        supports.append(tuple(face))
    require(len(set(supports)) == 6, 'Example 5 support coverage')
    (center, error), = full_section(perturbation, tuning.denominator, eps, normal, [[56, 209, 0]])
    floor = 2587 if sign > 0 else 2952
    require(0 < error < Rat(2, 10**27) and
            floor < 10**17 * (sign * center - error) < 10**17 * (sign * center + error) < floor + 1,
            'Example 5 wrong-side edge height')
    print(f'PASS strong Example 5 t={eps}: strict edges and jet, six boundary equilibria; '
          f'10^17 sH in ({floor},{floor + 1})')
    return 'strong', sign


def verify_class27(sign):
    eps = Rat(sign, 10000)
    weak = 6 * eps**2
    first = [1, -1, 0]
    last = [1, 1, -2]
    leading = [[1, 3, -4], [-5, 1, 4], [4, -4, 0]]
    perturbation = [[leading[row][col] - eps**2 * last[row] * last[col]
                     for col in range(3)] for row in range(3)]
    matrix, bound = check_system(perturbation, eps, [Rat(1, 3)] * 3, [1] * 3)
    for vector, expected in ((first, 4), ([1, 0, -1], 1 - 9 * eps**2),
                             ([0, 1, -1], 1 - 9 * eps**2)):
        check_direction(perturbation, eps, bound, vector, expected)
    for axis in range(3):
        invasion = [matrix[axis][axis] - row[axis] for row in matrix]
        require(invasion[(axis + sign) % 3] > 0 > invasion[(axis - sign) % 3], 'class 27')
    require(eps * (1 / matrix[2][2] - 1) > 0 > eps * (1 / matrix[0][0] - 1),
            'opposite axial heights')
    require(apply(perturbation, first) == [2 * left - 4 * right for left, right in zip(first, last)]
            and apply(perturbation, last) == [12 * left - weak * right
                                             for left, right in zip(first, last)], 'cyclic block')
    scale = eps / 3
    diagonal = Rat(1, 2) - 2 * scale
    other = Rat(1, 2) + weak * scale
    upper, lower = -12 * scale, 4 * scale
    determinant = diagonal * other - upper * lower
    trace = diagonal + other
    require(determinant > 0 and trace > 0, 'cyclic Sylvester divisors')
    mixed = (lower * (-6 * weak) - 4 * upper) / trace
    left = (4 * other + mixed * lower) / (2 * determinant)
    cross = (-4 * upper - mixed * diagonal) / (2 * determinant)
    right = (-mixed * upper - 6 * weak * diagonal) / (2 * determinant)
    require(2 * (diagonal * left + lower * cross) == 4 and
            trace * cross + upper * left + lower * right == 0 and
            2 * (upper * cross + other * right) == -6 * weak, 'cyclic tensor equation')
    positive_pivots([[left, cross], [cross, right]])
    require(4 * determinant * (left * right - cross**2) ==
            12 * (-2 * weak + 48 * scale**2 * (2 - weak)**2 / trace**2), 'cyclic determinant')
    print(f'PASS class 27 eps={eps}: strict edges and local jet, cyclic dominance, axial crossing')
    return 'cyclic', sign


def main():
    shears = []
    for data in ROWS:
        shears.append(verify_shear(*data))
    require(sorted(shears) == [(3, -1), (3, 1), (4, -1), (4, 1)], 'shear case multiplicities')
    comparisons = []
    for orientation in (1, -1):
        comparisons.append(verify_example_five(orientation))
        comparisons.append(verify_strong_five(orientation))
        comparisons.append(verify_class27(orientation))
    require(sorted(comparisons) == [(kind, sign) for kind in ('cyclic', 'saddle', 'strong')
                                    for sign in (-1, 1)], 'comparison case multiplicities')
    print(f'PASS: {len(shears)} shears (44 supports, 26 curved proper faces); '
          f'{len(comparisons)} comparisons (two saddle, two strong, two cyclic)')


if __name__ == '__main__':
    main()
