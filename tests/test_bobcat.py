"""Archive units, flux-conserving cache and stale-cache checks."""
import gzip
import io
from pathlib import Path
import tarfile
import tempfile
import unittest
import numpy as np
from nirspec_ninja.fixed_slit.bobcat import bin_mean, load_bobcat_templates


class BobcatTests(unittest.TestCase):
    def test_bin_integral_includes_partial_native_intervals(self):
        wave=np.array([.4,.8,1.4,2.,6.])
        flux=3*wave+2
        edges=np.array([.5,.7,1.2,3.,5.8])
        np.testing.assert_allclose(bin_mean(wave,flux,edges),3*(edges[:-1]+edges[1:])/2+2)

    def make_archive(self,path,temperature=800):
        wave=np.geomspace(.4,50.,1000)[::-1]
        # constant F_lambda converts to F_nu proportional to wavelength squared
        fnu=(wave*1.e4)**2/2.99792458e18
        text=f'{temperature} 1000 .28 0 1e5 0 1 1 Teff grav (MKS)\nmicrons Flux (erg/cm^2/s/Hz)\n'
        text+=''.join(f'{w:.12e} {f:.12e}\n' for w,f in zip(wave,fnu))
        raw=gzip.compress(text.encode())
        with tarfile.open(path,'w') as archive:
            info=tarfile.TarInfo(f'spectra/sp_t{temperature}g1000nc_m0.0.gz'); info.size=len(raw)
            archive.addfile(info,io.BytesIO(raw))

    def test_units_cache_reuse_and_replaced_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            archive=Path(tmp)/'spectra.tar'; cache=Path(tmp)/'cache.npz'
            self.make_archive(archive)
            templates,provenance=load_bobcat_templates(archive,cache)
            self.assertEqual(len(templates),1)
            template=next(iter(templates.values()))
            np.testing.assert_allclose(template.flux,1.,rtol=2e-7)
            self.assertAlmostEqual(template.wave[0]/1e4,.5,places=3)
            self.assertEqual(provenance['members'][0]['logg_cgs'],5.)
            self.assertFalse(provenance['cache_reused'])
            self.assertTrue(load_bobcat_templates(archive,cache)[1]['cache_reused'])
            self.make_archive(archive,900)
            updated,provenance=load_bobcat_templates(archive,cache)
            self.assertFalse(provenance['cache_reused'])
            self.assertIn('900K',next(iter(updated)))
            self.assertEqual(len(list(Path(tmp).iterdir())),2)


if __name__=='__main__':unittest.main()
