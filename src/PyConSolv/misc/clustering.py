import math

from .headless import ask


class Cluster:
    def __init__(self, clustering, engine='amber', options=None, forcefield='amber'):
        """
        Class to generate cpptraj input files for clustering

        Parameters:
            :param str clustering: clustering method

        Class variables:
            - self.engine - simulation engine to be used
            - self.runtypes - clustering methods in cpptraj
            - self.clustering - chosen clustering method
            - self.kmeans - template input file for kmeans clustering
            - self.dpeaks - template input file for dpeaks clustering
            - self.dbscan - template input file for dbscan clustering
            - self.hierarchical - template input file for hierarchical clustering
        """

        self.options = options
        self.engine = engine
        self.forcefield = forcefield
        if engine == 'gromacs':
            self.suffix = 'xtc'
        else:
            self.suffix = 'nc'
        self.runtypes = ['kmeans', 'hierarchical', 'dbscan', 'dpeaks']
        self.clustering = clustering
        self.kmeans = r"""parm LIG_dry.prmtop
trajin dry_aligned.{}
cluster c1 \
 kmeans clusters {} randompoint maxit 500 \
 rms !@H= \
 sieve {} random \
 out cnumvtime.dat \
 summary summary.dat \
 info info.dat \
 cpopvtime cpopvtime.agr normframe \
 repout rep repfmt pdb \
 singlerepout singlerep.nc singlerepfmt netcdf \
 avgout avg avgfmt pdb
run
"""
        self.dbscan = r"""parm LIG_dry.prmtop
trajin dry_aligned.{}
cluster c1 \
 dbscan minpoints {} epsilon {} kdist {}\
 rms !@H= \
 sieve {} random \
 out cnumvtime.dat \
 summary summary.dat \
 info info.dat \
 cpopvtime cpopvtime.agr normframe \
 repout rep repfmt pdb \
 singlerepout singlerep.nc singlerepfmt netcdf \
 avgout avg avgfmt pdb
run
"""
        self.dpeaks = r"""parm LIG_dry.prmtop
trajin dry_aligned.{}
cluster c1 \
 dpeaks epsilon {} choosepoints auto \
 rms !@H= \
 sieve {} random \
 out cnumvtime.dat \
 summary summary.dat \
 info info.dat \
 cpopvtime cpopvtime.agr normframe \
 repout rep repfmt pdb \
 singlerepout singlerep.nc singlerepfmt netcdf \
 avgout avg avgfmt pdb
run
"""
        self.hierarchical = r"""parm LIG_dry.prmtop
trajin dry_aligned.{}
cluster c1 \
 hieragglo clusters {} {} \
 rms !@H= \
 sieve {} random \
 out cnumvtime.dat \
 summary summary.dat \
 info info.dat \
 cpopvtime cpopvtime.agr normframe \
 repout rep repfmt pdb \
 singlerepout singlerep.nc singlerepfmt netcdf \
 avgout avg avgfmt pdb
run
"""

    def createInput(self):
        def number(key, default=None, cast=int):
            prompt = f'Enter {key}' + (f' (default {default})' if default is not None else '') + ': '
            text = ask(self.options, key, prompt, default)
            if not text and default is not None:
                return default
            value = cast(text)
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f'{key} must be positive')
            return value

        match self.clustering:
            case 'kmeans':
                args = [number('clusters', 10)]
            case 'dbscan':
                args = [number('minpoints'), number('epsilon', cast=float), number('kdist')]
            case 'dpeaks':
                args = [number('epsilon', cast=float)]
            case 'hierarchical':
                clusters = number('clusters', 10)
                choices = ('linkage', 'averagelinkage', 'complete')
                linkage = ask(self.options, 'linkage', f'Enter linkage {choices}: ', 'averagelinkage')
                linkage = linkage or 'averagelinkage'
                if linkage not in choices:
                    raise ValueError(f'Unsupported linkage {linkage}. Choose from {choices}')
                args = [clusters, linkage]
            case _:
                raise ValueError(f'Unknown clustering method: {self.clustering}')
        template = getattr(self, self.clustering)
        if self.engine == 'gromacs':
            template = template.replace('LIG_dry.prmtop', 'LIG_dry.top')
        elif self.engine == 'openmm' and self.forcefield == 'charmm':
            template = template.replace('LIG_dry.prmtop', 'system.psf')
        return template.format(self.suffix, *args, number('sieve', 10))
