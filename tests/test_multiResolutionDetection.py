# This file is part of meas_algorithms.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import unittest
import unittest.mock

import numpy as np
from astropy.table import Table

import lsst.afw.detection as afwDet
import lsst.afw.image as afwImage
import lsst.afw.math as afwMath
import lsst.afw.table as afwTable
import lsst.geom
import lsst.pex.config
import lsst.pipe.base as pipeBase
import lsst.scarlet.lite as scl
import lsst.utils.tests
from lsst.meas.algorithms import MultiResolutionDetectionConfig, MultiResolutionDetectionTask
from lsst.meas.algorithms import PsfGenerationError
from lsst.meas.algorithms import multiResolutionDetection
from lsst.meas.algorithms.multiResolutionDetection import SIGMA_TO_FWHM
from lsst.meas.algorithms.testUtils import plantSources


class MultiResolutionDetectionTaskTestCase(lsst.utils.tests.TestCase):

    def setUp(self) -> None:
        self.bbox = lsst.geom.Box2I(lsst.geom.Point2I(0, 0), lsst.geom.Extent2I(128, 128))
        self.kwid = 11
        self.sky = 100.0
        self.starSigma = 2.0
        # (x, y, counts, sigma) for each planted star.
        self.coords = [(30, 30, 5000, self.starSigma),
                       (80, 90, 8000, self.starSigma),
                       (60, 20, 3000, self.starSigma)]
        # One compact and one broad source, for `_makeExtendedExposure`.
        self.extendedCoords = [(1040, 2040, 6000, self.starSigma),
                               (1110, 2110, 60000, 9.0)]

    def _makeExposure(self, offset: int = 0) -> afwImage.Exposure:
        coords = [(x, y, counts + offset, sigma) for x, y, counts, sigma in self.coords]
        return plantSources(self.bbox, self.kwid, self.sky, coords, addPoissonNoise=True)

    def _makeExtendedExposure(self) -> afwImage.Exposure:
        """Plant one compact and one broad source, at a non-zero origin."""
        bbox = lsst.geom.Box2I(lsst.geom.Point2I(1000, 2000), lsst.geom.Extent2I(180, 180))
        return plantSources(bbox, 15, self.sky, self.extendedCoords, addPoissonNoise=True)

    def _makeTask(self, **kwargs) -> MultiResolutionDetectionTask:
        """Make a task from config options, keeping the schema it was built
        with as ``task.schema`` for `_runTask`."""
        schema = afwTable.SourceTable.makeMinimalSchema()
        task = MultiResolutionDetectionTask(schema=schema, config=MultiResolutionDetectionConfig(**kwargs))
        task.schema = schema
        return task

    def _assertPlantedSources(self, results: pipeBase.Struct) -> None:
        """Check that the sources are the planted stars and nothing else."""
        self.assertEqual(len(results.sources), len(self.coords))
        found = set()
        for source in results.sources:
            peaks = source.getFootprint().getPeaks()
            self.assertEqual(len(peaks), 1)
            found.add((peaks[0].getIx(), peaks[0].getIy()))
        self.assertEqual(found, {(x, y) for x, y, _, _ in self.coords})

    def _runTask(
        self,
        task: MultiResolutionDetectionTask,
        exposure: afwImage.Exposure | afwImage.MultibandExposure,
        **kwargs,
    ) -> pipeBase.Struct:
        """Run detection, checking that it leaves the pixels alone.

        Detection works on copies of the pixels; only the re-estimated
        background is subtracted from the image in place.
        """
        image = exposure.image.array.copy()
        variance = exposure.variance.array.copy()
        results = task.run(afwTable.SourceTable.make(task.schema), exposure, **kwargs)
        # A plane with no data is NaN, which the numpy comparison accepts.
        if not task.config.reEstimateBackground:
            np.testing.assert_array_equal(exposure.image.array, image)
        np.testing.assert_array_equal(exposure.variance.array, variance)
        return results

    def testConfigValidation(self) -> None:
        """The config must reject the background steps this task does not
        implement, and allow the base task's background re-estimation."""
        config = MultiResolutionDetectionConfig(reEstimateBackground=True)
        self.assertFalse(config.doTempLocalBackground)
        self.assertFalse(config.doTempWideBackground)
        config.validate()
        for name in ("doTempLocalBackground", "doTempWideBackground"):
            config = MultiResolutionDetectionConfig(**{name: True})
            with self.assertRaises(lsst.pex.config.FieldValidationError):
                config.validate()

    def testExtendedSourceFootprints(self) -> None:
        """Footprints must follow the extended flux that the starlet
        coefficients suppress, stay in the exposure's coordinate system, and
        hold the peaks that the peak table assigns to them."""
        exposure = self._makeExtendedExposure()
        task = self._makeTask(reEstimateBackground=False)
        config = task.config
        results = self._runTask(task, exposure)

        self.assertEqual(results.positive.getRegion(), exposure.getBBox())
        footprints = results.positive.getFootprints()
        self.assertEqual(len(footprints), 2)
        for footprint in footprints:
            self.assertTrue(exposure.getBBox().contains(footprint.getBBox()))

        starlets, sigma = scl.detection.build_detection_starlets(
            exposure.image.array[None],
            exposure.variance.array[None],
            scales=config.starletScales,
            generation=config.generation,
        )
        scales = np.arange(config.firstScale, len(starlets) - 1)
        starletResult = scl.detection.detect_peaks(
            detection_image=starlets[scales],
            sigma=sigma[scales],
            link_radius=scl.detection.starlet_link_radius(scales, self.starSigma*SIGMA_TO_FWHM),
            origin=(exposure.getY0(), exposure.getX0()),
            min_separation=0,
            min_area=config.minPixels,
            peak_thresh=config.peakThreshold,
            footprint_thresh=config.filterThreshold,
            psf_fwhm=self.starSigma*SIGMA_TO_FWHM,
            kappa=config.saddleThreshold,
        )
        # A starlet coefficient footprint stops inside its source, so it is
        # smaller than the chi^2 footprint of the same source.
        for x, y, _, _ in self.extendedCoords:
            (footprint,) = [fp for fp in footprints if fp.contains(lsst.geom.Point2I(x, y))]
            starletAreas = []
            for starletFootprint in starletResult.footprints:
                row, column = y - starletFootprint.yx0[0], x - starletFootprint.yx0[1]
                data = starletFootprint.data
                if 0 <= row < data.shape[0] and 0 <= column < data.shape[1] and data[row, column]:
                    starletAreas.append(int(data.sum()))
            self.assertGreater(len(starletAreas), 0)
            self.assertGreater(footprint.getArea(), max(starletAreas))

        # Every footprint holds at least one peak, brightest first, and the
        # peak table indexes the footprint each peak was placed in.
        for footprint in footprints:
            self.assertGreater(len(footprint.getPeaks()), 0)
            peakValues = [peak["peakValue"] for peak in footprint.getPeaks()]
            self.assertEqual(peakValues, sorted(peakValues, reverse=True))

        self.assertIn("footprint", results.peaks.colnames)
        for row in results.peaks:
            if row["footprint"] < 0:
                continue
            footprint = footprints[row["footprint"]]
            self.assertTrue(footprint.contains(lsst.geom.Point2I(row["x"], row["y"])))
        self.assertEqual(sum(len(fp.getPeaks()) for fp in footprints),
                         int((results.peaks["footprint"] >= 0).sum()))

    def testPerBandPsfWidths(self) -> None:
        """Bands with different PSF widths are each correlated with their own
        PSF, so the convolution trims them by different amounts and the
        footprints are limited to the region that every band keeps."""
        bands = ["g", "r", "i"]
        psfSigmas = [1.5, 2.5, 4.0]
        # A star inside the border that only the widest band loses.
        edgeX, edgeY = 11, 64
        exposures = []
        for bandSigma in psfSigmas:
            coords = [(x, y, counts, bandSigma) for x, y, counts, _ in self.coords]
            coords.append((edgeX, edgeY, 8000, bandSigma))
            exposure = plantSources(self.bbox, self.kwid, self.sky, coords, addPoissonNoise=True)
            exposure.setPsf(afwDet.GaussianPsf(self.kwid, self.kwid, bandSigma))
            exposures.append(exposure)
        mExposure = afwImage.MultibandExposure.fromExposures(bands, exposures)

        # Growing the footprints would push them back into the border.
        task = self._makeTask(reEstimateBackground=False, nSigmaToGrow=0)

        singles = list(mExposure.singles)
        psfs = task._getDetectionPsfs(singles, None)
        radii = [psf.computeShape(psf.getAveragePosition()).getDeterminantRadius() for psf in psfs]
        self.assertFloatsAlmostEqual(np.array(radii), np.array(psfSigmas), atol=1e-6)
        self.assertGreater(len(set(psf.getDimensions().getX() for psf in psfs)), 1)

        results = self._runTask(task, mExposure)
        self.assertGreater(len(results.positive.getFootprints()), 0)
        for footprint in results.positive.getFootprints():
            self.assertGreater(len(footprint.getPeaks()), 0)

        # Each band flags the border its own kernel could not reach as EDGE.
        borders = [psf.getDimensions().getX()//2 for psf in psfs]
        self.assertEqual(len(set(borders)), len(bands))
        for single, border in zip(singles, borders):
            edge = (single.mask.array & single.mask.getPlaneBitMask("EDGE")) > 0
            self.assertTrue(edge[:, :border].all())
            self.assertFalse(edge[border:-border, border:-border].any())

        # The edge star is outside the border of two of the bands, but the
        # coadd is only defined where all three are, so it has a peak and no
        # footprint.
        self.assertLess(sorted(borders)[1], edgeX)
        self.assertLess(edgeX, max(borders))
        common = lsst.geom.Box2I(self.bbox)
        common.grow(-max(borders))
        for footprint in results.positive.getFootprints():
            self.assertTrue(common.contains(footprint.getBBox()))
        edgePeak = results.peaks[(results.peaks["x"] == edgeX) & (results.peaks["y"] == edgeY)]
        self.assertEqual(len(edgePeak), 1)
        self.assertEqual(edgePeak["footprint"][0], -1)

    def testPeakValueFromDetectionImage(self) -> None:
        """A peak's value must be read off the image its footprint came from,
        not carried over from the starlet significance map."""
        exposure = self._makeExtendedExposure()
        task = self._makeTask(reEstimateBackground=False, nSigmaToGrow=0)
        results = self._runTask(task, exposure)

        peakRows = {(row["x"], row["y"]): row for row in results.peaks if row["footprint"] >= 0}
        self.assertGreater(len(peakRows), 0)
        differs = False
        for footprint in results.positive.getFootprints():
            for peak in footprint.getPeaks():
                row = peakRows[(peak.getIx(), peak.getIy())]
                # Every peak is above the footprint threshold on that image.
                self.assertGreater(peak["peakValue"], task.config.thresholdValue)
                if abs(peak["peakValue"] - row["peak_sigma"]) > 1e-4:
                    differs = True
        self.assertTrue(differs, "peakValue should not simply mirror peak_sigma")

    def testNoRedundantThresholding(self) -> None:
        """Each polarity is thresholded once, on the coadd built for it, even
        when background re-estimation asks for both."""
        exposure = self._makeExposure()
        cases = (("positive", True, 2), ("positive", False, 1),
                 ("both", True, 2), ("both", False, 2),
                 ("negative", True, 2), ("negative", False, 1))
        for polarity, reEstimateBackground, expected in cases:
            # Growing also builds a FootprintSet, which would be counted below.
            task = self._makeTask(
                thresholdPolarity=polarity,
                reEstimateBackground=reEstimateBackground,
                nSigmaToGrow=0,
            )

            original = multiResolutionDetection.afwDet.FootprintSet
            scans = []

            def counting(*args, **kwargs):
                # The thresholding constructor takes an image and a threshold;
                # FootprintSet(bbox) takes neither.
                if len(args) > 1:
                    scans.append(args[1])
                return original(*args, **kwargs)

            with unittest.mock.patch.object(multiResolutionDetection.afwDet, "FootprintSet", counting):
                self._runTask(task, exposure.clone())
            self.assertEqual(len(scans), expected,
                             f"thresholdPolarity={polarity}, "
                             f"reEstimateBackground={reEstimateBackground}")

    def testThresholdTypeValidation(self) -> None:
        """thresholdType selects the noise the bands are divided by, so only
        the two standard deviation choices mean anything here."""
        self.assertEqual(MultiResolutionDetectionConfig().thresholdType, "pixel_stdev")
        config = MultiResolutionDetectionConfig()
        for thresholdType in ("pixel_stdev", "stdev"):
            config.thresholdType = thresholdType
            config.validate()
        for thresholdType in ("value", "variance"):
            config.thresholdType = thresholdType
            with self.assertRaises(lsst.pex.config.FieldValidationError):
                config.validate()

    def testBandNoise(self) -> None:
        """The per-pixel noise follows the variance plane, and the single
        value skips the pixels with no usable variance."""
        convolved = afwImage.MaskedImageF(self.bbox)
        convolved.variance.array[:] = 4.0
        convolved.variance.array[:40] = 0.0
        convolved.mask.array[:40] |= convolved.mask.getPlaneBitMask("NO_DATA")

        task = self._makeTask(thresholdType="pixel_stdev")
        perPixel = task._bandNoise(convolved)
        self.assertEqual(np.shape(perPixel), convolved.image.array.shape)
        self.assertFloatsAlmostEqual(perPixel[40:], 2.0)

        task = self._makeTask(thresholdType="stdev")
        single = task._bandNoise(convolved)
        self.assertEqual(np.shape(single), ())
        # A raw median over the whole plane would be dragged to zero.
        self.assertFloatsAlmostEqual(float(single), 2.0)

    def testThresholdTypeReachesPeakDetection(self) -> None:
        """The filtered planes are standardized by the same noise as the
        footprints, so the choice reaches scarlet lite too."""
        exposure = self._makeExtendedExposure()
        builders = {"starlet": "build_detection_starlets",
                    "compensatedPsf": "build_compensated_gaussians"}
        for peakFilter, builder in builders.items():
            for thresholdType, varianceMode in multiResolutionDetection.VARIANCE_MODE.items():
                task = self._makeTask(
                    peakFilter=peakFilter,
                    thresholdType=thresholdType,
                    reEstimateBackground=False,
                )
                seen = []
                original = getattr(multiResolutionDetection.scl.detection, builder)

                def recording(*args, **kwargs):
                    seen.append(kwargs["variance_mode"])
                    return original(*args, **kwargs)

                with unittest.mock.patch.object(multiResolutionDetection.scl.detection, builder, recording):
                    results = self._runTask(task, exposure.clone())
                self.assertEqual(seen, [varianceMode])
                self.assertEqual(results.sigma.ndim, 4)
                # The noise the planes were divided by follows the choice.
                noiseShape = exposure.image.array.shape if varianceMode == "pixel" else (1, 1)
                self.assertEqual(results.sigma.shape[-2:], noiseShape)

    def testThresholdTypeChangesFootprints(self) -> None:
        """The footprints follow the noise that thresholdType names: the
        per-pixel noise detects more where the variance is low and less where
        it is high than their median does."""
        base = self._makeExtendedExposure()
        # The compact source is in the half with the lower variance and the
        # broad one in the half with the higher variance.
        step = 90
        base.variance.array[:, :step] *= 0.25
        detected = {}
        for thresholdType in ("pixel_stdev", "stdev"):
            # Growing would hide the pixels the threshold itself selects.
            task = self._makeTask(
                thresholdType=thresholdType,
                reEstimateBackground=False,
                nSigmaToGrow=0,
            )
            exposure = base.clone()
            results = self._runTask(task, exposure)
            self.assertGreater(len(results.positive.getFootprints()), 0)
            mask = exposure.mask
            detected[thresholdType] = (mask.array & mask.getPlaneBitMask("DETECTED")) > 0

        # The smoothing blends the variance across the step.
        margin = 10
        lowVariance = np.s_[:, :step - margin]
        highVariance = np.s_[:, step + margin:]
        perPixel, single = detected["pixel_stdev"], detected["stdev"]
        self.assertTrue(np.all(perPixel[lowVariance] >= single[lowVariance]))
        self.assertGreater(perPixel[lowVariance].sum(), single[lowVariance].sum())
        self.assertTrue(np.all(perPixel[highVariance] <= single[highVariance]))
        self.assertLess(perPixel[highVariance].sum(), single[highVariance].sum())

    def testImageUnchangedWithoutPsf(self) -> None:
        """Leaving out a band with no PSF must still act on a copy of the
        remaining bands."""
        bands = ["g", "r", "i"]
        exposures = [self._makeExposure() for _ in bands]
        exposures[1].setPsf(None)
        mExposure = afwImage.MultibandExposure.fromExposures(bands, exposures)
        mExposure.mask.array[:, 10:20, 10:20] |= mExposure["g"].mask.getPlaneBitMask("BAD")
        task = self._makeTask(reEstimateBackground=False, excludeMaskPlanes=["BAD"])
        # The check is in `_runTask`.
        self._runTask(task, mExposure)

    def testBadPixelSuppressionKeepsCleanBand(self) -> None:
        """A source flagged bad in every band but one is still detected, seeded
        by the clean band, and the other sources are untouched."""
        bands = ["g", "r", "i"]
        exposures = [self._makeExposure(offset=1000 * i) for i in range(len(bands))]
        mExposure = afwImage.MultibandExposure.fromExposures(bands, exposures)

        # Flag the first source's core as saturated in every band but g.
        x, y = self.coords[0][0], self.coords[0][1]
        for single in mExposure.singles[1:]:
            single.mask.array[y - 3:y + 4, x - 3:x + 4] |= single.mask.getPlaneBitMask("SAT")

        task = self._makeTask(excludeMaskPlanes=["SAT"])
        results = self._runTask(task, mExposure)

        # The mask does not move a peak, so each one is at its planted pixel.
        peaks = results.peaks
        matched = peaks[(peaks["y"] == y) & (peaks["x"] == x)]
        self.assertEqual(len(matched), 1)
        # Only bit 0, the clean g band, seeds it: no other band and no chi
        # coadd plane.
        self.assertEqual(int(matched["band_flags"][0]), 1)
        # The other planted sources are still found in every band and in the
        # chi coadd plane.
        allPlanes = (1 << len(bands) + 1) - 1
        for sx, sy, _, _ in self.coords[1:]:
            other = peaks[(peaks["y"] == sy) & (peaks["x"] == sx)]
            self.assertEqual(len(other), 1)
            self.assertEqual(int(other["band_flags"][0]), allPlanes)

    def testSaturatedStar(self) -> None:
        """A star with no clean band still gets a single peak, inside of a
        footprint that covers its core."""
        bands = ["g", "r", "i"]
        x, y = 70, 60
        trail = lsst.geom.Box2I(lsst.geom.Point2I(x - 1, y), lsst.geom.Extent2I(3, 35))
        core = lsst.geom.Box2I(lsst.geom.Point2I(x - 4, y - 4), lsst.geom.Extent2I(9, 9))
        # The last case is a core that has no data in the bands that flag it
        # as saturated.
        for lastPlane, isMissing in (("SAT", False), ("NO_DATA", False), ("SAT", True)):
            exposures = []
            for band in bands:
                coords = self.coords + [(x, y, 2e6, self.starSigma)]
                exposure = plantSources(self.bbox, 21, self.sky, coords, addPoissonNoise=True)
                plane = lastPlane if band == bands[-1] else "SAT"
                for box in (core, trail):
                    view = exposure.mask[box]
                    view.array[:] |= view.getPlaneBitMask(plane)
                    if isMissing:
                        view.array[:] |= view.getPlaneBitMask("NO_DATA")
                        exposure.image[box].array[:] = np.nan
                        exposure.variance[box].array[:] = np.nan
                exposures.append(exposure)
            mExposure = afwImage.MultibandExposure.fromExposures(bands, exposures)

            task = self._makeTask(reEstimateBackground=False, thresholdPolarity="both")
            results = self._runTask(task, mExposure)

            peaks = results.peaks[results.peaks["saturated"]]
            self.assertEqual(len(peaks), 1)
            self.assertEqual((peaks["x"][0], peaks["y"][0], peaks["polarity"][0]), (x, y, 1))
            footprint = results.positive.getFootprints()[peaks["footprint"][0]]
            self.assertTrue(footprint.contains(lsst.geom.Point2I(x, y)))
            inCore = [peak for peak in footprint.getPeaks() if core.contains(peak.getI())]
            self.assertEqual(len(inCore), 1)
            # The value comes from the detection image, not the NaN
            # significance of the inserted peak.
            self.assertGreater(inCore[0]["peakValue"], task.config.thresholdValue)

    def testBadPixelDilationSuppressesPeak(self) -> None:
        """Growing badPixelDilation suppresses a peak that a smaller radius,
        which does not reach the source, leaves in place."""
        exposure = self._makeExposure()
        x, y = self.coords[0][0], self.coords[0][1]
        # Flag a pixel a few pixels off the source center in the only band.
        exposure.mask.array[y, x - 4] |= exposure.mask.getPlaneBitMask("SAT")

        def countNearFirst(dilation: float) -> int:
            single = exposure.clone()
            task = self._makeTask(excludeMaskPlanes=["SAT"], badPixelDilation=dilation)
            results = self._runTask(task, single)
            peaks = results.peaks
            near = peaks[(np.abs(peaks["y"] - y) <= 2) & (np.abs(peaks["x"] - x) <= 2)]
            return len(near)

        # A radius short of the source keeps the peak; one that reaches its
        # center drops it.
        self.assertEqual(countNearFirst(1.0), 1)
        self.assertEqual(countNearFirst(6.0), 0)

    def testSingleBand(self) -> None:
        """Detection on a single-band exposure recovers the planted sources."""
        exposure = self._makeExposure()
        task = self._makeTask()
        results = self._runTask(task, exposure)

        self._assertPlantedSources(results)
        self.assertEqual(results.numPos, len(results.positive.getFootprints()))
        self.assertIsInstance(results.positive, afwDet.FootprintSet)
        self.assertIsNone(results.negative)
        self.assertIsInstance(results.background, afwMath.BackgroundList)
        # The one layer is the re-estimated background.
        self.assertEqual(len(results.background), 1)
        # The result has everything that the base task returns.
        for attr in ("factor", "factorNeg", "numPosPeaks", "numNeg", "numNegPeaks"):
            self.assertTrue(hasattr(results, attr), attr)
        # Re-estimating the background thresholds both polarities.
        self.assertIsInstance(results.positiveThreshold, afwDet.Threshold)
        self.assertIsInstance(results.negativeThreshold, afwDet.Threshold)

        # The finest scale and the coarse residual are not searched.
        nTemplates = task.config.starletScales - task.config.firstScale
        imageShape = exposure.image.array.shape
        self.assertEqual(results.detectionImage.shape, (nTemplates, 1) + imageShape)
        # The significance map adds a chi coadd plane to the band.
        self.assertEqual(results.significanceMap.shape, (nTemplates, 2) + imageShape)

        # The scarlet intermediate products are attached to the result as
        # astropy tables. Every star is a candidate in each plane of each
        # template, and those merge into one position and one peak per star.
        nStars = len(self.coords)
        expected = {"peaks": nStars, "candidates": nStars*nTemplates*2, "positions": nStars}
        for attr, nRows in expected.items():
            table = getattr(results, attr)
            self.assertIsInstance(table, Table)
            self.assertEqual(len(table), nRows)
            # Only the positive polarity was searched for peaks.
            self.assertTrue(np.all(table["polarity"] == 1))

        # The DETECTED plane on the exposure is the footprints, which cover
        # the stars.
        mask = exposure.mask
        detected = (mask.array & mask.getPlaneBitMask("DETECTED")) > 0
        footprintMask = afwImage.Mask(exposure.getBBox())
        for footprint in results.positive.getFootprints():
            footprint.spans.setMask(footprintMask, 1)
        np.testing.assert_array_equal(detected, footprintMask.array > 0)
        for x, y, _, _ in self.coords:
            self.assertTrue(detected[y, x])

    def testMultiBand(self) -> None:
        """Detection on a MultibandExposure produces a single merged catalog
        and sets the DETECTED plane in every band."""
        bands = ["g", "r", "i"]
        exposures = [self._makeExposure(offset=1000 * i) for i in range(len(bands))]
        mExposure = afwImage.MultibandExposure.fromExposures(bands, exposures)

        task = self._makeTask()
        results = self._runTask(task, mExposure)

        self._assertPlantedSources(results)
        # One plane per band, followed by their chi^2 coadd.
        self.assertEqual(results.significanceMap.shape[1], len(bands) + 1)
        self.assertEqual(results.detectionImage.shape[1], len(bands))
        # One background per band, so that each can be added back to its own.
        self.assertEqual(len(results.background), len(bands))
        for background in results.background:
            self.assertIsInstance(background, afwMath.BackgroundList)
            # The one layer is the re-estimated background of that band.
            self.assertEqual(len(background), 1)
        for single in mExposure.singles:
            mask = single.mask
            detected = (mask.array & mask.getPlaneBitMask("DETECTED")) > 0
            self.assertGreater(detected.sum(), 0)

    def testBandWithoutPsf(self) -> None:
        """A band with no PSF is left out of the detection, but still gets
        its DETECTED plane and its background."""
        bands = ["g", "r", "i"]
        exposures = [self._makeExposure(offset=1000 * i) for i in range(len(bands))]
        exposures[1].setPsf(None)
        # A star that only the band with no PSF has must not be detected.
        x, y = 100, 40
        lone = plantSources(self.bbox, self.kwid, 0, [(x, y, 8000, self.starSigma)], addPoissonNoise=False)
        exposures[1].image.array += lone.image.array
        mExposure = afwImage.MultibandExposure.fromExposures(bands, exposures)

        task = self._makeTask()
        with self.assertLogs(task.log.name, level="WARNING") as cm:
            results = self._runTask(task, mExposure)
        self.assertIn("['r']", cm.output[0])

        self._assertPlantedSources(results)
        self.assertEqual(results.detectionImage.shape[1], len(bands) - 1)
        self.assertEqual(results.significanceMap.shape[1], len(bands))
        distance = np.hypot(results.peaks["x"] - x, results.peaks["y"] - y)
        self.assertGreater(distance.min(), 5)
        self.assertEqual(len(results.background), len(bands))
        for single in mExposure.singles:
            mask = single.mask
            detected = (mask.array & mask.getPlaneBitMask("DETECTED")) > 0
            self.assertGreater(detected.sum(), 0)

        # An explicit sigma stands in for the PSF, so every band is used.
        results = self._runTask(task, mExposure, sigma=self.starSigma)
        self.assertEqual(results.detectionImage.shape[1], len(bands))

    def testNoPsf(self) -> None:
        """Detection fails if no band has a PSF and no sigma is given."""
        bands = ["g", "r"]
        exposures = [self._makeExposure() for _ in bands]
        for exposure in exposures:
            exposure.setPsf(None)
        task = self._makeTask()
        with self.assertRaises(PsfGenerationError):
            self._runTask(task, exposures[0])
        mExposure = afwImage.MultibandExposure.fromExposures(bands, exposures)
        with self.assertRaises(PsfGenerationError):
            self._runTask(task, mExposure)

    def testCompensatedPsf(self) -> None:
        """The compensated PSF filter finds the stars in a single plane per
        band."""
        bands = ["g", "r", "i"]
        exposures = [self._makeExposure(offset=1000 * i) for i in range(len(bands))]
        mExposure = afwImage.MultibandExposure.fromExposures(bands, exposures)

        task = self._makeTask(
            peakFilter="compensatedPsf",
            thresholdPolarity="both",
            reEstimateBackground=False,
        )
        results = self._runTask(task, mExposure)

        self.assertEqual(results.detectionImage.shape, (1, len(bands)) + mExposure.image.array.shape[1:])
        self.assertEqual(results.significanceMap.shape[:2], (1, len(bands) + 1))
        # Every star is a peak in each band and in the chi^2 plane.
        positive = results.peaks[results.peaks["polarity"] == 1]
        allPlanes = (1 << len(bands) + 1) - 1
        for x, y, _, _ in self.coords:
            distance = np.hypot(positive["x"] - x, positive["y"] - y)
            self.assertLessEqual(distance.min(), 1)
            self.assertEqual(positive["band_flags"][np.argmin(distance)], allPlanes)
        self.assertTrue(np.all(results.peaks["template"] == 0))
        self.assertEqual(len(results.peaks.meta["link_radius"]), 1)
        self.assertIsInstance(results.negative, afwDet.FootprintSet)

    def testBothFilters(self) -> None:
        """The "both" filter searches the first starlet scale and the
        compensated PSF as two templates."""
        bands = ["g", "r", "i"]
        exposures = [self._makeExposure(offset=1000 * i) for i in range(len(bands))]

        results = {}
        for peakFilter in ("starlet", "compensatedPsf", "both"):
            # Detection sets EDGE, which a later run would exclude.
            mExposure = afwImage.MultibandExposure.fromExposures(
                bands, [exposure.clone() for exposure in exposures]
            )
            task = self._makeTask(peakFilter=peakFilter, reEstimateBackground=False)
            results[peakFilter] = self._runTask(task, mExposure)

        both = results["both"]
        self.assertEqual(both.detectionImage.shape, (2, len(bands)) + mExposure.image.array.shape[1:])
        np.testing.assert_array_equal(both.detectionImage[0], results["starlet"].detectionImage[0])
        np.testing.assert_array_equal(both.detectionImage[1], results["compensatedPsf"].detectionImage[0])
        np.testing.assert_array_equal(both.sigma[0], results["starlet"].sigma[0])
        np.testing.assert_array_equal(both.sigma[1], results["compensatedPsf"].sigma[0])
        np.testing.assert_array_equal(
            both.peaks.meta["link_radius"],
            [results["starlet"].peaks.meta["link_radius"][0],
             results["compensatedPsf"].peaks.meta["link_radius"][0]],
        )
        # Every star is found in both templates.
        for x, y, _, _ in self.coords:
            distance = np.hypot(both.peaks["x"] - x, both.peaks["y"] - y)
            self.assertLessEqual(distance.min(), 1)
            self.assertEqual(both.peaks["template_flags"][np.argmin(distance)], 0b11)

    def testStructureColumns(self) -> None:
        """The structure threshold must reach the peak table, and the peak
        count must agree with the ids."""
        exposure = self._makeExposure()
        for threshold, expectStructures in ((1.0, True), (1e6, False)):
            task = self._makeTask(reEstimateBackground=False, structureThreshold=threshold)
            results = self._runTask(task, exposure)

            peaks = results.peaks
            self.assertEqual(peaks.meta["structure_thresh"], threshold)
            structureId = np.asarray(peaks["structure_id"])
            structurePeaks = np.asarray(peaks["structure_peaks"])
            self.assertEqual(bool((structureId > 0).any()), expectStructures)
            self.assertEqual(bool((structurePeaks > 0).any()), expectStructures)
            for structure in np.unique(structureId[structureId > 0]):
                members = structureId == structure
                self.assertTrue((structurePeaks[members] == members.sum()).all())
            self.assertTrue((structurePeaks[structureId == 0] == 0).all())

    def testNegativePolarity(self) -> None:
        """Negative detection on a negated image gives the positive detections
        of the original image."""
        positiveExposure = self._makeExposure()
        negativeExposure = positiveExposure.clone()
        negativeExposure.image.array *= -1
        positive = self._runTask(
            self._makeTask(reEstimateBackground=False, thresholdPolarity="positive"), positiveExposure
        )
        negative = self._runTask(
            self._makeTask(reEstimateBackground=False, thresholdPolarity="negative"), negativeExposure
        )

        self.assertIsNone(positive.negative)
        self.assertIsNone(negative.positive)
        self.assertEqual(positive.numPos, len(self.coords))
        self.assertEqual((negative.numPos, negative.numNeg), (0, positive.numPos))
        for footprint, mirrored in zip(positive.positive.getFootprints(), negative.negative.getFootprints()):
            self.assertEqual(footprint.spans, mirrored.spans)
        self.assertTrue(np.all(positive.peaks["polarity"] == 1))
        self.assertTrue(np.all(negative.peaks["polarity"] == -1))
        for name in ("x", "y", "footprint", "peak_sigma"):
            np.testing.assert_array_equal(positive.peaks[name], negative.peaks[name])

        mask = positiveExposure.mask
        detected = (mask.array & mask.getPlaneBitMask("DETECTED")) > 0
        mask = negativeExposure.mask
        detectedNegative = (mask.array & mask.getPlaneBitMask("DETECTED_NEGATIVE")) > 0
        np.testing.assert_array_equal(detected, detectedNegative)
        self.assertFalse(np.any(mask.array & mask.getPlaneBitMask("DETECTED")))

    def testBothPolarities(self) -> None:
        """With thresholdPolarity='both', a negative source is detected next
        to the positive ones and flagged in the catalog."""
        exposure = self._makeExposure()
        x, y = 100, 40
        hole = plantSources(self.bbox, self.kwid, 0, [(x, y, 6000, self.starSigma)], addPoissonNoise=False)
        exposure.image.array -= hole.image.array
        task = self._makeTask(reEstimateBackground=False, thresholdPolarity="both")
        results = self._runTask(task, exposure)

        self.assertIsInstance(results.positive, afwDet.FootprintSet)
        self.assertIsInstance(results.negative, afwDet.FootprintSet)
        self.assertEqual((results.numPos, results.numNeg), (len(self.coords), 1))
        self.assertIsNotNone(task.negativeFlagKey)
        found = {}
        for source in results.sources:
            (peak,) = source.getFootprint().getPeaks()
            found[(peak.getIx(), peak.getIy())] = source.get(task.negativeFlagKey)
        expected = {(sx, sy): False for sx, sy, _, _ in self.coords}
        expected[(x, y)] = True
        self.assertEqual(found, expected)

        # The peak table records both polarities. The filter rings around a
        # source, so each has peaks of the other polarity next to it, but
        # those are outside of every footprint of their own polarity.
        peaks = results.peaks[results.peaks["footprint"] >= 0]
        polarity = {(row["x"], row["y"]): row["polarity"] for row in peaks}
        self.assertEqual(polarity, {position: -1 if isNegative else 1
                                    for position, isNegative in expected.items()})


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
