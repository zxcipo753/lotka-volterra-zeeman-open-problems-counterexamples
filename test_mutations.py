"""Replay negative controls on temporary copies, never on the release verifier."""

from pathlib import Path
from subprocess import run
from sys import executable
from tempfile import TemporaryDirectory


SERIES = ('(-eps)**order', '(eps)**order')
UNIFORM = ('last = Rat(2, size) * (1 - count * eps / size**2)', 'last = slopes[-1] / sum(slopes)')
RECURRENCE = '1 - eps * (right - 1)'
SECOND_ROW = '(3, -1, Rat(180000001, 29988000), 15)'
CONTROLS = (
    ('reversed_series', 'facet series evaluation', [SERIES]),
    ('duplicate_row', 'shear case multiplicities',
     [(SECOND_ROW, '(3, 1, Rat(180000001, 30012000), 15)')]),
    ('last_series_sign', 'facet series evaluation',
     [(SERIES[0], '(eps if order == 7 else -eps)**order')]),
    ('last_barrier_sign', 'barrier differential residual',
     [(RECURRENCE, '1 + (eps if degree == 22 else -eps) * (right - 1)')]),
    ('late_facet_operator', 'facet differential residual',
     [('2 * factor + power * value', '2 * factor + (-1 if order >= 5 else 1) * power * value')]),
    ('missing_row', 'shear case multiplicities', [('for data in ROWS:', 'for data in ROWS[1:]:')]),
    ('false_equilibrium_crossing', 'facet series evaluation', [UNIFORM, SERIES]),
    ('wrong_shear', 'exact shear', [('180000001, 30012000', '180000002, 30012000')]),
    ('wrong_interval', 'strict interior crossing interval', [(SECOND_ROW, SECOND_ROW.replace('15)', '16)'))]),
    ('forcing_sign', 'flow restriction', [(' - (rate + other) / 2', ' + (rate + other) / 2')]),
    ('transport_sign', 'transported surface form',
     [('divisor = base - eps * (rate + other)', 'divisor = base + eps * (rate + other)')]),
    ('boundary_sign', 'every boundary equilibrium on expected side',
     [('require(eps * height < 0,', 'require(eps * height > 0,')]),
    ('barrier_sign', 'barrier differential residual', [(RECURRENCE, '1 + eps * (right - 1)')]),
    ('dominance_sign', 'class 27', [(' % 3] > 0 > invasion', ' % 3] < 0 < invasion')]),
    ('saddle_sign', 'sum-zero quadratic value', [('[-1, 4, -3], -12', '[-1, 4, -3], 12')]),
    ('vertex_constant', 'vertex saddle and shape polynomial',
     [('polynomial = (4 * (count + ordinary)', 'polynomial = (3 * (count + ordinary)')]),
    ('equilibrium_ray', 'crossing ray is not the facet equilibrium', [UNIFORM]),
)


def main():
    source = Path(__file__).with_name('verify.py').read_text(encoding='utf-8')
    command = [executable, '-I', '-S', '-OO', '-B']
    if len(CONTROLS) != 17 or len({name for name, _, _ in CONTROLS}) != 17:
        raise RuntimeError('incomplete negative controls')
    with TemporaryDirectory(prefix='lv-check-') as folder:
        baseline = Path(folder, 'baseline.py')
        baseline.write_text(source, encoding='utf-8')
        run(command + [str(baseline)], check=True)
        for name, message, edits in CONTROLS:
            mutant = source
            for before, after in edits:
                if mutant.count(before) != 1 or before == after:
                    raise RuntimeError(f'{name}: ambiguous or ineffective replacement')
                mutant = mutant.replace(before, after)
            path = Path(folder, name + '.py')
            path.write_text(mutant, encoding='utf-8')
            result = run(command + [str(path)], capture_output=True, text=True)
            if result.returncode != 1 or not result.stderr.rstrip().endswith('ArithmeticError: ' + message):
                raise RuntimeError(f'{name}: unexpected exit {result.returncode}\n{result.stderr}')
            print(f'REJECT {name}: exit {result.returncode}, ArithmeticError: {message}', flush=True)
    print(f'PASS: baseline exit 0; {len(CONTROLS)} arithmetic rejections')


if __name__ == '__main__':
    main()
