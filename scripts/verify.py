"""Check archived input/log pairs and five-point derivatives offline."""
import csv
import math
import re
from cases import ROOT


def table(name):
    with (ROOT / 'data' / name).open() as source:
        return list(csv.DictReader(source))


def check_log(case, energy, warning=None):
    folder = ROOT / 'inputs' / 'abacus' / case
    for name in ('INPUT', 'STRU', 'KPT'):
        assert (folder / name).is_file(), folder
    pp = re.search(r'^pseudo_dir\s+(\S+)', (folder / 'INPUT').read_text(), re.M)[1]
    for atom in ('H', 'O'):
        assert (folder / pp / f'{atom}_ONCV_PBE-1.0.upf').is_file(), folder
    out = ROOT / 'outputs' / 'abacus' / case
    text = (out / 'running_scf.log').read_text()
    if warning:
        assert warning in (out / 'warning.log').read_text() and '!FINAL_ETOT_IS' not in text, case
    else:
        assert '#SCF IS CONVERGED#' in text, case
        value = re.findall(r'!FINAL_ETOT_IS\s+(\S+)', text)[-1]
        assert float(value) == float(energy), case


def logs():
    results = {}
    for r in table('raw_points.csv'):
        results['initial/' + r['label']] = (r['energy_eV'], None)
    for r in table('plane-zero/points.csv'):
        results['plane-zero/' + r['label']] = (r['energy_eV'], 'nks == 0' if int(r['status']) else None)
    for r in table('axis/raw_points.csv'):
        tag = r['job'].split('-')[1]
        results[f"axis/{tag}/{r['label']}"] = (
            r['energy'], 'symmetry must preserve the open axis' if int(r['status']) else None)
    for r in table('labels/comparison.csv'):
        for tag in ('old', 'new'):
            results[f"labels/{tag}/{r['label']}"] = (r[tag + '_ETOT'], None)
    base = ROOT / 'inputs' / 'abacus'
    cases = [p.parent.relative_to(base).as_posix() for p in base.rglob('INPUT')]
    for case in cases:
        check_log(case, *results[case])
    assert len(cases) == 195
    refs = table('reference.csv')
    for r in refs:
        case = 'cp2k_reference/{shape}_{L}_{q}'.format(**r)
        assert (ROOT / 'inputs' / case / 'mt.inp').is_file()
        text = (ROOT / 'outputs' / case / 'cp2k.out').read_text()
        value = re.search(r'ENERGY\|.*?(\S+)\s*$', text)[1]
        assert 'SCF run converged' in text and float(value) == float(r['energy_Ha']), case
    print(len(cases), 'ABACUS cases and', len(refs), 'CP2K references checked')


def derivatives():
    rows = table('five_point.csv') + table('plane-zero/five_point.csv')
    for r in rows:
        e = [float(r[f'E{i}']) for i in range(-2, 3)]
        derivative = (e[0] - e[4] + 8 * (e[3] - e[1])) / (12 * float(r['h']))
        scale = -1
        if r['unit'] == 'kbar':
            area = 5.4 * (5.9 if '_rect_' in r.get('label', '') else 5.4 * math.sqrt(3) / 2)
            scale = -1602.176634 / (15 * area)
        assert math.isclose(derivative * scale, float(r['five_point']), abs_tol=1e-10), r
    print(len(rows), 'five-point derivatives checked')


if __name__ == '__main__':
    logs()
    derivatives()
