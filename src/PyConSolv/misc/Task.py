from pathlib import Path

from ..ConfGen import PyConSolv, restore_directory
from .fragmenting import Fragmentor
from .frcmod_merge import merge_fragment_frcmod


# Setup formats this just like the normal ORCA optimization template.
# Frequency and single-point inputs must use the normal unconstrained template.
_HYDROGEN_OPT = '''{}
{}
{}

%PAL NPROCS {} END
%maxcore {}
%geom optimizehydrogens true
end

%scf
maxiter 350
end

* xyzfile {} {} input.xyz
'''


class Task:
    def __init__(self, inputfilepath: str, resp_engine=None, headless=None, qm_backend='orca'):
        self.inputfilepath = str(Path(inputfilepath).resolve())
        self.resp_engine = resp_engine
        self.headless = headless
        self.conf = PyConSolv(self.inputfilepath, resp_engine=resp_engine, headless=headless, qm_backend=qm_backend)

    def parametrize(self, charge: int = 0, method: str = 'PBE0', basis: str = 'def2-SVP',
                    dsp: str = None, cpu: int = 12, solvent: str = 'Water',
                    multiplicity: int = 1, engine: str = 'amber', opt: bool = True,
                    box: int = 20, rst: bool = False, memory: int = 2000,
                    cart: str = None, cartstr: int = 100):
        """Run standard parametrization (non-fragment mode)."""
        return self.conf.run(charge, method, basis, dsp, cpu, memory,
                             solvent, multiplicity, engine, opt, box,
                             rst, cart, cartstr)

    @staticmethod
    def _review(filename, radius):
        from tkinter import Tk
        from .ui import FragmentReviewGUI

        window = Tk()
        window.title('Fragment Review - PyConSolv')
        review = FragmentReviewGUI(window, str(filename), radius)
        window.protocol('WM_DELETE_WINDOW', review.cancel)
        window.mainloop()
        window.destroy()
        return review.is_confirmed()

    @restore_directory
    def fragment(self, charge: int = 0, method: str = 'PBE0', basis: str = 'def2-SVP',
                 dsp: str = None, cpu: int = 12, solvent: str = 'Water',
                 multiplicity: int = 1, engine: str = 'amber', opt: bool = True,
                 box: int = 20, rst: bool = False, memory: int = 2000,
                 radius: float = 4.0, cart: str = None, cartstr: int = 100,
                 forcefield: str = 'amber', charge_method: str = 'resp',
                 fragment_charge: int = None, fragment_multiplicity: int = None):
        """Compute the Hessian on a capped fragment and fit charges on the full system."""
        if forcefield not in ('amber', 'charmm'):
            raise ValueError(f'Unsupported force field: {forcefield}')
        if fragment_charge is None:
            fragment_charge = charge
        if fragment_multiplicity is None:
            fragment_multiplicity = multiplicity
        if fragment_multiplicity < 1:
            raise ValueError('Fragment multiplicity must be positive.')

        self.conf.startInfo()
        source = Path(self.inputfilepath)
        base = source.parent
        # The full job's setup reorders input.xyz. Its mapper still references
        # the original order, so extract from that same geometry on restart.
        if source.name == 'input.xyz' and (base / 'pyconsolv.restart').is_file():
            source = base / 'input.xyz.original'
        frag = Fragmentor(str(source), radius=radius)
        frag.checkBreakPoint()
        coords = frag.cutStructure()
        folder = base / 'substructure'
        folder.mkdir(exist_ok=True)
        target = folder / 'substructure.xyz'
        if (folder / 'pyconsolv.restart').is_file():
            if coords != (folder / 'input.xyz.original').read_text():
                raise ValueError('The selected fragment has changed. Start in a fresh calculation directory.')
        target.write_text(coords)
        print(f'Extracted {len(frag.keep)} atoms around {len(frag.metal_indices)} metal(s) to {target}')
        if self.headless is None and not self._review(target, radius):
            print('Fragment review cancelled.')
            return 0

        options = self.headless
        if options is not None:
            options = {**options, **options.get('substructure', {})}
            options.pop('save_solvent', None)
            # Fragment labels are local to the capped model.
            options['atom_parameters'] = self.headless.get('substructure', {}).get('atom_parameters', {})
        model = PyConSolv(str(target), resp_engine=self.resp_engine, headless=options,
                          qm_backend=self.conf.qm_backend)
        model.qm_fit_charges = False
        model.qm_hydrogens_only = True
        model.checkRestart()
        relax_h = bool(frag.hydrogenate_list) or any(frag.xyz.atoms[i] == 'H' for i in frag.keep)
        qm = dict(method=method, basis=basis, dsp=dsp, cpu=cpu, memory=memory)
        if not model.setup(charge=fragment_charge, multiplicity=fragment_multiplicity,
                           cpcm=solvent, opt=relax_h, prepare_ions=False,
                           customOrcaInput=_HYDROGEN_OPT if relax_h else None, **qm):
            return 0
        if not model.run_qm(opt=relax_h, freq=True):
            return 0

        # The fragment and full geometries are reordered independently before
        # ORCA. Relate them through the original XYZ, excluding artificial caps.
        retained = [None if i in frag.hydrogenate_list else i for i in frag.keep]
        full_indices = [retained[model.map.mapAtom(i + 1) - 1] for i in range(len(retained))]
        if forcefield == 'charmm':
            hess = folder / 'orca_calculations/freq/orca_freq.hess'
            optimized = folder / 'orca_calculations/opt/orca_opt.xyz'
            for path in (hess, optimized):
                if not path.is_file():
                    raise FileNotFoundError(f'Missing fragment QM output: {path}')
            return self.conf.runCharmmFromFragment(
                fragment_hess_file=str(hess), fragment_xyz_file=str(optimized),
                full_indices=full_indices, charge=charge, solvent=solvent,
                multiplicity=multiplicity, opt=opt, box=box,
                charge_method=charge_method, **qm)

        # Only the fragment bonded terms are used. Fitting charges or building
        # a topology for this capped model would be redundant.
        if model.restart < 3 and not model.antechamber():
            return 0
        if model.restart < 6:
            if not model.MCPB_setup_step(use_qm=True):
                return 0
            model.restarter.write('mcpb')

        self.conf.fragment_full = True
        self.conf.checkRestart()
        if not self.conf.setup(charge=charge, multiplicity=multiplicity, cpcm=solvent, opt=opt, **qm):
            return 0
        if rst:
            self.conf.checkRT()

        if not self.conf.run_qm(opt=opt, freq=False):
            return 0
        if self.conf.restart < 3 and not self.conf.antechamber():
            return 0
        if self.conf.restart < 5 and not self.conf.multiwfn(cpu):
            return 0
        if self.conf.restart < 6:
            if not self.conf.MCPB_setup_step(use_qm=False):
                return 0
            mapped = [self.conf.map.mapReference(idx + 1) - 1 if idx is not None else None
                      for idx in full_indices]
            types = merge_fragment_frcmod(Path(model.MCPB), Path(self.conf.MCPB), mapped)
            print(f'Fragment to full metal-site types: {types}')
            if not self.conf.MCPB_finalize():
                return 0
        if self.conf.restart < 7 and not self.conf.tleap(solvent, box):
            return 0
        if engine == 'openmm':
            return 1
        if self.conf.restart < 8 and not self.conf.equilibration(cpu, engine, cart=cart, cartstr=cartstr):
            return 0
        if self.conf.restart < 9 and not self.conf.prepareSimulation(solvent, engine, cart=cart, cartstr=cartstr):
            return 0
        print('Fragment-based parametrization complete!')
        return 1
