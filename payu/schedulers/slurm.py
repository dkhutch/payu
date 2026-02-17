"""Functions to support Slurm scheduling.

:copyright: Copyright 2011 Marshall Ward, see AUTHORS for details.
:license: Apache License, Version 2.0, see LICENSE for details.
"""

# Standard library
import os
import re
import sys
import shlex
import subprocess

from payu.fsops import check_exe_path
from payu.schedulers.scheduler import Scheduler


class Slurm(Scheduler):
    # TODO: __init__

    def submit(self, pbs_script, pbs_config, pbs_vars=None, python_exe=None):
        """Prepare a correct PBS command string"""

        if python_exe is None:
            python_exe = sys.executable

        if pbs_vars is None:
            pbs_vars = {}

        payu_path = pbs_vars.get('PAYU_PATH', os.path.dirname(sys.argv[0]))
        pbs_script = check_exe_path(payu_path, pbs_script)

        platform = pbs_config.get('platform', {})
        max_cpus_per_node = platform.get('nodesize', 33)
        ncpus = pbs_config.get('ncpus')
        n_nodes = int(ncpus / max_cpus_per_node)
        if n_nodes == 0:
            n_nodes = 1

        queue = pbs_config.get('queue')
        
        pbs_flags = []
        pbs_flags.append('--time={}'.format(pbs_config.get('walltime')))
        # pbs_flags.append('--nodes={}'.format(n_nodes))
        pbs_flags.append('--ntasks={}'.format(ncpus))
        # pbs_flags.append('--exclusive')
        # pbs_flags.append('--mem={}'.format(pbs_config.get('mem')))
        pbs_flags.append('--mem-per-cpu={}'.format(pbs_config.get('mem-per-cpu')))
        pbs_flags.append('--account={}'.format(pbs_config.get('project')))
        pbs_flags.append('--job-name={}'.format(pbs_config.get('jobname')))
        if queue=='debug':
            pbs_flags.append('--qos=debug')

        # Construct job submission command
        cmd = 'sbatch {flags} --wrap="{python} {script}"'.format(
            flags=' '.join(pbs_flags),
            python=python_exe,
            script=pbs_script
        )

        return cmd
