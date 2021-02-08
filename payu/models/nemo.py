"""payu.models.nemo
   ================

   Driver interface to NEMO

   :copyright: Copyright 2016 Marshall Ward, see AUTHORS for details
   :license: Apache License, Version 2.0, see LICENSE for details
"""

import os
import shutil
import subprocess as sp
import shlex

from payu.fsops import mkdir_p
from payu.models.model import Model


class Nemo(Model):

    def __init__(self, expt, name, config):
        super(Nemo, self).__init__(expt, name, config)

        self.model_type = 'nemo'
        self.default_exec = 'opa'

        self.config_files = [
            'namelist',
            'namelist_ice',
            'xmlio_server.def',
            'iodef.xml'
        ]

    def archive(self, **kwargs):

        # Remove symbolic links
        for f in os.listdir(self.work_input_path):
            f_path = os.path.join(self.work_input_path, f)
            if os.path.islink(f_path):
                os.remove(f_path)

        # Archive the restart files
        print("restart path", self.restart_path)
        mkdir_p(self.restart_path)

        restart_files = [f for f in os.listdir(self.work_input_path)
                         if 'restart' in f]

        for f in restart_files:
            f_src = os.path.join(self.work_input_path, f)
            if f.endswith('restart_ice.nc'):
                shutil.move(f_src, os.path.join(self.restart_path, 'restart_ice_in.nc'))
            elif f.endswith('restart.nc'):
                shutil.move(f_src, os.path.join(self.restart_path, 'restart.nc'))
            else:
                shutil.move(f_src, self.restart_path)

        assert os.path.isfile(os.path.join(self.restart_path, 'restart.nc')), 'restart.nc does not exist'
        assert os.path.isfile(os.path.join(self.restart_path, 'restart_ice_in.nc')), 'restart_ice_in.nc does not exist'


    def collate(self):
        here = os.getcwd()
        os.chdir(self.output_path)
        combine_script = self.expt.config.get('collate_script')
        combine_path = os.path.join(self.expt.lab.bin_path, combine_script)
        sp.check_call(combine_path)
        os.chdir(here)