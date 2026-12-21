"""Analyze a solvated periodic trajectory separately from dry clustering."""
import argparse
import math
from pathlib import Path
import re
import subprocess


def commands(solute, solvent, inner=3.4, outer=5.0, cutoff=12.0, snapshots=False):
    """Build cpptraj actions. Masks are simple residue lists, e.g. :1-3 and :WAT."""
    for mask in (solute, solvent):
        if not re.fullmatch(r':[A-Za-z0-9_+\-]+(?:,[A-Za-z0-9_+\-]+)*', mask):
            raise ValueError('Use a simple residue mask such as :1-3 or :WAT')
    if solute == solvent:
        raise ValueError('Solute and solvent must be disjoint')
    if not all(map(math.isfinite, (inner, outer, cutoff))) or not (0 < inner < outer and cutoff > 0):
        raise ValueError('Require finite 0 < inner < outer and positive energy cutoff')
    lines = [
        'autoimage anchor ' + solute,
        f'watershell {solute} out shells.dat lower {inner} upper {outer} {solvent}',
        f'lie interaction {solute} {solvent} out interaction.dat cutvdw {cutoff} cutelec {cutoff}',
    ]
    if snapshots:
        # Select whole solvent residues dynamically. Keep the solute for context.
        lines.append(f'mask ({solute}|({solvent}&({solute}<:{inner}))) maskpdb shell.pdb')
    return '\n'.join(lines + ['run', ''])


def analyze(topology, trajectory, directory, deck):
    inputs = [Path(p).resolve(strict=True) for p in (topology, trajectory)]
    if not all(p.is_file() for p in inputs):
        raise ValueError('Specify topology and trajectory files')
    folder = Path(directory)
    folder.mkdir(parents=True, exist_ok=False)
    (folder / 'solvation.in').write_text(deck)
    with (folder / 'cpptraj.log').open('w') as log:
        proc = subprocess.run(['cpptraj', '-p', str(inputs[0]), '-y', str(inputs[1]),
                               '-i', 'solvation.in'], cwd=folder, stdout=log,
                              stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(f'cpptraj failed. See {folder / "cpptraj.log"}')
    counts = []
    for name in ('shells.dat', 'interaction.dat'):
        output = folder / name
        if not output.is_file():
            raise RuntimeError(f'Missing {output}. Check cpptraj.log')
        with output.open() as stream:
            count = 0
            for line in stream:
                if not line.strip() or line.lstrip().startswith('#'):
                    continue
                fields = line.split()
                if len(fields) < 3 or not all(math.isfinite(float(x)) for x in fields):
                    raise ValueError(f'Invalid data in {output}')
                count += 1
        counts.append(count)
    if not counts[0] or counts[0] != counts[1]:
        raise RuntimeError(f'Empty or inconsistent frame counts {counts}. Check cpptraj.log')
    if 'maskpdb' in deck and not any(p.stat().st_size for p in folder.glob('shell.pdb*')):
        raise RuntimeError('No shell snapshots written. Check cpptraj.log')
    return counts[0]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('topology', help='Solvated AMBER prmtop')
    parser.add_argument('trajectory', help='Matching trajectory with periodic box')
    parser.add_argument('--solute', required=True, help='Solute residue mask, e.g. :1-3')
    parser.add_argument('--solvent', default=':WAT', help='Disjoint solvent residue mask')
    parser.add_argument('--inner', type=float, default=3.4)
    parser.add_argument('--outer', type=float, default=5.0)
    parser.add_argument('--cutoff', type=float, default=12.0)
    parser.add_argument('--snapshots', action='store_true', help='Write a PDB per frame')
    parser.add_argument('--output', default='solvation', help='New results directory')
    args = parser.parse_args(argv)
    try:
        deck = commands(args.solute, args.solvent, args.inner, args.outer, args.cutoff, args.snapshots)
        frames = analyze(args.topology, args.trajectory, args.output, deck)
    except (OSError, ValueError, RuntimeError) as error:
        parser.error(str(error))
    print(f'Analyzed {frames} frames in {args.output}')


if __name__ == '__main__':
    main()
