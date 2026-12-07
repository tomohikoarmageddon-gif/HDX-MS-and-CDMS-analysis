"""Smoke and numerical checks using only generated, nonexperimental spectra."""
import contextlib
import io
import os
import runpy
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import nano_dsf_meltcurve as nano

ROOT=Path(__file__).resolve().parents[1]


class NanoDSFTests(unittest.TestCase):
    def test_sample_label_conventions(self):
        self.assertEqual(nano.parse_sample_id("01mM_CaCl2")["concentration_mM"],.1)
        self.assertEqual(nano.parse_sample_id("10mM_MgCl2")["ion"],"Mg")
        self.assertEqual(nano.parse_sample_id("0mM_control")["ion"],"Control")

    def test_duplicate_capillary_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            source=Path(directory)/"map.csv"
            pd.DataFrame({"Capillary":[1,1],"Sample ID":["0mM_control","10mM_CaCl2"]}).to_csv(source,index=False)
            with self.assertRaises(ValueError):
                nano.read_sample_map(source)

    def test_synthetic_pipeline_replicates_and_outputs(self):
        temperatures=np.arange(40.,85.01,.5)
        data={};mapping=[]
        for cap in range(1,10):
            group=(cap-1)//3
            label=("0mM_control","10mM_CaCl2","10mM_MgCl2")[group]
            shift=(0.,2.,1.)[group]+((cap-1)%3-1)*.1
            data[f"Temperature for Cap.{cap} (°C)"]=temperatures
            data[f"Ratio 350 nm / 330 nm for Cap.{cap}"]=.8+.4/(1+np.exp(-(temperatures-75-shift)/1.2))
            data[f"Turbidity for Cap.{cap}"]=np.full_like(temperatures,999.)
            mapping.append({"Capillary":cap,"Sample ID":label})
        with tempfile.TemporaryDirectory() as directory:
            directory=Path(directory)
            scan,dataset_map=directory/"scan.csv",directory/"sample_map.csv"
            pd.DataFrame(data).to_csv(scan,index=False)
            pd.DataFrame(mapping).to_csv(dataset_map,index=False)
            config=nano.AnalysisConfig(grid_step_c=.5,dpi=72)
            with patch.object(nano,"configure_publication_style",lambda:matplotlib.rcParams.update({"font.family":"DejaVu Sans"})):
                outputs=nano.run_analysis(scan,dataset_map,directory/"results",config)
            summary=pd.read_csv(outputs["mean_curves"])
            tm=pd.read_csv(outputs["tm_summary"])
            long=pd.read_csv(outputs["long_data"])
            self.assertEqual(len(tm),3)
            self.assertTrue((summary["n"]==3).all())
            self.assertTrue((summary["sd_normalized_ratio"]>=0).all())
            self.assertTrue(np.allclose(summary["sem_normalized_ratio"],summary["sd_normalized_ratio"]/np.sqrt(3)))
            self.assertTrue(summary["mean_normalized_ratio"].between(-1e-10,1+1e-10).all())
            self.assertFalse(any("turbidity" in c.lower() for c in long.columns))
            self.assertTrue(tm["tm_c_abs_derivative"].between(72,80).all())
            self.assertEqual(len(outputs["figures"]),6)
            self.assertTrue(all(p.is_file() and p.stat().st_size>0 for p in outputs["figures"]))


class CDMSTests(unittest.TestCase):
    def test_attached_script_on_synthetic_two_peak_spectrum(self):
        masses=np.linspace(3_000_000.,5_800_000.,1000)
        intensity=.05*np.exp(-(masses-3_700_000.)**2/(2*50_000.**2))+np.exp(-(masses-4_600_000.)**2/(2*200_000.**2))
        with tempfile.TemporaryDirectory() as directory:
            directory=Path(directory);(directory/"data").mkdir()
            pd.DataFrame({"Neutral Mass":masses,"Intensity":intensity}).to_csv(directory/"data/cdms_spectrum.csv",index=False)
            previous=Path.cwd()
            try:
                os.chdir(directory)
                with patch.object(plt,"show"),contextlib.redirect_stdout(io.StringIO()):
                    result=runpy.run_path(str(ROOT/"cdms/AAV_Full vs Empty.py"))
            finally:
                os.chdir(previous);plt.close("all")
            self.assertAlmostEqual(float(result["popt"][1]),3_700_000.,places=2)
            self.assertAlmostEqual(float(result["popt"][4]),4_600_000.,places=2)
            self.assertAlmostEqual(result["emptyratio"]+result["fullratio"],100.,places=8)
            expected_full=200_000/(.05*50_000+200_000)*100
            self.assertAlmostEqual(result["fullratio"],expected_full,places=3)
            self.assertTrue((directory/"data/cdms_spectrum_plot.png").is_file())


if __name__=="__main__":
    unittest.main()
