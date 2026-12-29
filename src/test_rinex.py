"""RINEX 3 observation mapping. Run with python -m unittest discover -s src."""

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import config_f9p
import config_phone
from rinex import rnx_decode
from rtkcmn import rSIG


class TestObservationSlots(unittest.TestCase):
    def read(self, system, types, rows, cfg=config_f9p, skip=()):
        signals = cfg.sig_tbl.copy()
        signals['2L'] = rSIG.L2L
        config = SimpleNamespace(sig_tbl=signals, freq_ix0=cfg.freq_ix0,
                                 freq_ix1=cfg.freq_ix1, gnss_t=cfg.gnss_t,
                                 skip_sig_tbl={sys: skip for sys in cfg.gnss_t})
        decoder = rnx_decode(config)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'test.obs'
            with path.open('w') as fp:
                fp.write(f'{"     3.04           OBSERVATION DATA    M":60}RINEX VERSION / TYPE\n')
                for i in range(0, len(types), 13):
                    prefix = f'{system}  {len(types):3d} ' if i == 0 else ' '*7
                    fp.write(f'{prefix}{" ".join(types[i:i+13]):53}SYS / # / OBS TYPES\n')
                fp.write(' '*60 + 'END OF HEADER\n')
                fp.write(f'> 2024 12 15 15 27 18.0000000  0{len(rows):3d}\n')
                for sat, row in enumerate(rows, 1):
                    fields = [f'{row.get(t, ""):>16}' for t in types]
                    fp.write(f'{system}{sat:02d}' + ''.join(fields).rstrip() + '\n')
            try:
                decoder.decode_obsfile(config, str(path), None)
            finally:
                if decoder.fobs:
                    decoder.fobs.close()
        return decoder.obslist[0]

    def test_partial_signal_table(self):
        # #11: 2L is enabled but 2S still occupies four columns in the file.
        types = 'C1C L1C D1C S1C C2L L2L D2L S2L C2S L2S D2S S2S'.split()
        row = dict(zip(types, ['11.0 4', '12.015', '13  ', '14  ',
                               '21.0 6', '22.027', '23  ', '24  '] + ['99  ']*4))
        obs = self.read('G', types, [row])
        for actual, expected in [(obs.P, [11, 21]), (obs.L, [12, 22]),
                                 (obs.D, [13, 23]), (obs.S, [14, 24]),
                                 (obs.Pstd, [4, 6]), (obs.Lstd, [5, 7]),
                                 (obs.lli, [1, 2])]:
            np.testing.assert_array_equal(actual[0], expected)

    def test_alternative_tracking_codes(self):
        types = 'C1C L1C S1C C2W L2W S2W C2X L2X S2X'.split()
        w = {'C2W': '10  ', 'L2W': '11  ', 'S2W': '45  '}
        x = {'C2X': '20  ', 'L2X': '22  '}
        rows = [w, x, dict(w, **x), dict(w, L2W='0  ', **x)]
        obs = self.read('G', types, rows)
        np.testing.assert_array_equal(obs.P[:, 1], [10, 20, 10, 20])
        np.testing.assert_array_equal(obs.L[:, 1], [11, 22, 11, 22])
        np.testing.assert_array_equal(obs.S[:, 1], [45, 0, 45, 0])
        obs = self.read('G', types, rows, skip=[rSIG.L2W])
        np.testing.assert_array_equal(obs.L[:, 1], [0, 22, 22, 22])

    def test_configured_galileo_band_and_reordered_fields(self):
        types = 'L5Q L7Q L1X C5Q C7Q C1X'.split()
        row = {t: t[1] + '  ' for t in types}
        for cfg, expected in [(config_phone, 5), (config_f9p, 7)]:
            obs = self.read('E', types, [row], cfg)
            np.testing.assert_array_equal(obs.P[0], [1, expected])
            np.testing.assert_array_equal(obs.L[0], [1, expected])

    def test_code_only(self):
        row = {'C1C': '123  ', 'S1C': '45  ', 'C2C': '456  ', 'S2C': '40  '}
        obs = self.read('R', ['C1C', 'S1C', 'C2C', 'S2C'], [row])
        np.testing.assert_array_equal(obs.P[0], [123, 456])
        np.testing.assert_array_equal(obs.S[0], [45, 40])
        np.testing.assert_array_equal(obs.L[0], [0, 0])

    def test_continuation_and_only_second_band(self):
        types = 'C5I L5I S5I C5Q L5Q S5Q C5X L5X S5X C2S L2S D2S S2S C2L L2L'.split()
        row = {'C5Q': '51  ', 'L5Q': '52  ', 'C2L': '21  ', 'L2L': '22  '}
        obs = self.read('G', types, [row])
        np.testing.assert_array_equal(obs.P[0], [0, 21])
        np.testing.assert_array_equal(obs.L[0], [0, 22])
        np.testing.assert_array_equal(obs.lli[0], [0, 0])
