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

from __future__ import annotations

__all__ = ("MultiResolutionDetectionConfig", "MultiResolutionDetectionTask")

from contextlib import contextmanager
from typing import cast

import numpy as np
from astropy.stats import gaussian_sigma_to_fwhm
from astropy.table import Table
from numpy.lib import recfunctions as rfn

import lsst.afw.detection as afwDet
import lsst.afw.image as afwImage
import lsst.afw.math as afwMath
import lsst.afw.table as afwTable
import lsst.geom as geom
import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase
import lsst.scarlet.lite as scl
from lsst.utils.timer import timeMethod

from .detection import PsfGenerationError, SourceDetectionConfig, SourceDetectionTask


# Conversion from Gaussian sigma to full width at half maximum.
# This is also the default minimum FWHM when the exposure has no usable PSF.
SIGMA_TO_FWHM = gaussian_sigma_to_fwhm

# The scarlet lite name for each threshold type, so that the peaks and the
# footprints are standardized by the same noise.
VARIANCE_MODE = {"pixel_stdev": "pixel", "stdev": "median"}


class MultiResolutionDetectionConfig(SourceDetectionConfig):
    """Configuration parameters for the MultiResolutionDetectionTask.
    """
    peakFilter = pexConfig.ChoiceField[str](
        doc="The compensated filter that peaks are detected in.",
        default="starlet",
        allowed={
            "starlet": "The starlet scales from firstScale up to starletScales, so that sources are "
                       "detected at several resolutions.",
            "compensatedPsf": "Each band convolved with a Gaussian approximation of its PSF, minus the "
                              "same image convolved a second time. This is a single resolution matched "
                              "to the PSF; the starlet fields are ignored.",
            "both": "The firstScale starlet followed by the compensated PSF. The compensated PSF "
                    "stands in for the coarser starlet scales, which are prone to peaks midway "
                    "between neighboring sources; starletScales is ignored.",
        },
    )
    starletScales = pexConfig.Field[int](
        doc="The maximum number of starlet scales to use in the multi-resolution detection.",
        default=3,
    )
    firstScale = pexConfig.Field[int](
        doc="The first starlet scale to use in the multi-resolution detection.",
        default=1,
    )
    generation = pexConfig.Field[int](
        doc="The generation of the starlet transform to use (1 or 2).",
        default=2,
    )
    peakThreshold = pexConfig.Field[float](
        doc="Threshold for detecting peaks within footprints, in sigma.",
        default=5.0,
    )
    filterThreshold = pexConfig.Field[float](
        doc="Threshold for the starlet coefficient footprints that peaks are detected on, in sigma.",
        default=2.0,
    )
    saddleThreshold = pexConfig.Field[float](
        doc="Minimum prominence of a peak above the saddle to a brighter peak, in sigma.",
        default=3.0,
    )
    badPixelDilation = pexConfig.Field[float](
        doc="Base radius in pixels by which the excludeMaskPlanes mask is grown before it suppresses "
            "peaks. Starlet ringing seeds false peaks in a halo around a bad region, so the "
            "suppression reaches beyond the flagged pixels. The kernel doubles in width with each "
            "starlet scale, so the radius applied at a scale grows with it. The current value is "
            "calibrated to DP2. Grow this only if false peaks persist around bright sources.",
        default=3.0,
    )
    structureThreshold = pexConfig.Field[float](
        doc="Threshold in sigma that connects the chi^2 coadd of the first starlet scale into "
            "structures. The peaks that share a structure, e.g. the arms and star forming regions "
            "of a galaxy, get a common structure_id in the peak table and its number of peaks in "
            "structure_peaks. Structures of two peaks are mostly blended stars, structures of three "
            "or more mostly shredded galaxies.",
        default=1.0,
    )

    def setDefaults(self) -> None:
        super().setDefaults()
        # Peaks come from the starlet coefficients, which are unaffected by a
        # low frequency background, so neither local nor wide temporary
        # background subtraction is implemented here. However, the background
        # re-estimation of the base task is used, since footprints are
        # detected on the image itself.
        self.doTempLocalBackground = False
        self.doTempWideBackground = False

        # Since we're detecting on a chi^2 image, we don't need to grow the
        # pixels by as much to get the same effective detection area.
        self.nSigmaToGrow = 1.0

        # Since peak detection is in starlet space, merged across many bands
        # and scales, setting a higher minimum number of pixels for a detected
        # footprint helps remove spurious detections due to noise fluctuations.
        self.minPixels = 8

        # We want to remove peak detections from bands where they have
        # a bad pixel mask. This removes a lot of junk around saturated
        # stars but allows through detections from bands without masked
        # pixels.
        self.excludeMaskPlanes = ["BAD", "SAT", "EDGE", "NO_DATA"]

    def validate(self) -> None:
        super().validate()
        for name in ("doTempLocalBackground", "doTempWideBackground"):
            if getattr(self, name):
                raise pexConfig.FieldValidationError(
                    getattr(self.__class__, name), self,
                    f"{name} must be False for MultiResolutionDetectionTask"
                )
        if self.thresholdType not in VARIANCE_MODE:
            raise pexConfig.FieldValidationError(
                self.__class__.thresholdType, self,
                "thresholdType must be 'pixel_stdev' or 'stdev' for MultiResolutionDetectionTask: "
                "the bands are divided by their noise before they are coadded, so the chi^2 detection "
                "image is in sigma and there is no image in counts to threshold"
            )


class MultiResolutionDetectionTask(SourceDetectionTask):
    """Detect peaks and footprints of sources in an image.

    Parameters
    ----------
    schema:
        Schema object used to create the output `lsst.afw.table.SourceCatalog`.
    **kwds:
        Keyword arguments passed to `lsst.pipe.base.Task.__init__`.

    Notes
    -----
    This task uses the starlet transform as a compensated filter to detect
    sources at multiple scales, and (optionally) multiple bands. With
    ``config.peakFilter="compensatedPsf"`` the starlet scales are replaced by
    a single compensated Gaussian matched to the PSF of each band, and with
    ``config.peakFilter="both"`` the first starlet scale is searched alongside
    that compensated Gaussian.
    Once the filtered planes are built, a significance map is made that
    converts images into units of sigma and creates a chi^2 image
    (if multiple bands are used). Candidate peaks are then detected in each
    significance map using a watershed algorithm. Next the peaks are merged
    across bands and scales to produce a final catalog of detected sources.

    The footprints come from the image itself rather than from the starlet
    coefficients. To create them, every band is correlated with its own
    PSF, the bands are coadded into a chi^2 detection image in units of sigma,
    and that image is thresholded as in the base task.
    Each peak is then inserted into the footprint that contains it, and
    footprints with no peak are dropped. We use this procedure instead of
    using the footprints built off of the compensated filter intentionally, as
    they remove signal from lower scales, so the footprints do not capture the
    full extent of the source. Instead

    The algorithm, and a comparison with `DynamicDetectionTask`, is described
    in DMTN-360 [3]_.

    References
    ----------
    .. [1] Lupton, R. H., "chi^2 coadds", 2021, section 1.2.2.

    .. [2] Szalay, A. S., Connolly, A. J., and Szokoly, G. P., "Simultaneous
    Multicolor Detection of Faint Galaxies in the Hubble Deep Field",
    The Astronomical Journal, vol. 117, no. 1, pp. 68-74, 1999.
    doi:10.1086/300689.

    .. [3] Moolekamp, F. E., "The New MultiBandDetectionTask", DMTN-360,
    2026. https://dmtn-360.lsst.io
    """
    ConfigClass = MultiResolutionDetectionConfig
    _DefaultName = "multiResolutionDetection"

    @timeMethod
    def run(
        self,
        table: afwTable.SourceTable,
        exposure: afwImage.Exposure | afwImage.MultibandExposure,
        doSmooth: bool = True,
        sigma: float | None = None,
        clearMask: bool = True,
        expId: int | None = None,
        background: afwMath.BackgroundList | list[afwMath.BackgroundList] | None = None,
        backgroundToPhotometricRatio: afwImage.Image | None = None,
    ) -> pipeBase.Struct:
        r"""Detect sources and return a catalog of detections.

        Parameters
        ----------
        table:
            Table object that will be used to create the SourceCatalog.
        exposure:
            Exposure to process; the DETECTED mask plane will be set in-place.
            May be a single-band ``Exposure`` or a multi-band
            ``MultibandExposure``.
        doSmooth:
            If True, convolve each band with a Gaussian of width ``sigma``, or
            of the measured PSF width of ``exposure``, before the footprints
            are detected. The peaks are unaffected either way.
        sigma:
            Gaussian sigma of the PSF (pixels), used for smoothing and to grow
            footprint detections; if `None` it is measured from the PSF of the
            ``exposure``.
        clearMask:
            Clear DETECTED{,_NEGATIVE} planes before running detection.
        expId:
            Unused; retained for compatibility with the base task.
        background:
            Background that was already subtracted from the exposure; will be
            modified in-place if ``reEstimateBackground=True``. One per band
            for a ``MultibandExposure``.
        backgroundToPhotometricRatio:
            Image that a photometrically flattened single visit exposure is
            multiplied by to make it background flattened. Only used, and then
            required, if ``config.reEstimateBackground`` and
            ``config.doApplyFlatBackgroundRatio`` are both `True`. The
            exposure is multiplied by it while the background is fit and
            divided by it again afterwards; the ratio image is not modified.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            See `detectFootprints` for the contents, plus:

            ``sources``
                Detected sources on the exposure.
                (`lsst.afw.table.SourceCatalog`)

        Raises
        ------
        ValueError
            Raised in parent class if flags.negative is needed,
            but isn't in table's schema.
        PsfGenerationError
            Raised if ``sigma`` is `None` and no band has a usable PSF.

        Notes
        -----
        This override exists only to accept a `MultibandExposure` and to
        document the parameters that this task actually uses; the base
        implementation already delegates the detection to the overridden
        `detectFootprints`.
        """
        return super().run(
            table=table,
            exposure=exposure,
            doSmooth=doSmooth,
            sigma=sigma,
            clearMask=clearMask,
            expId=expId,
            background=background,
            backgroundToPhotometricRatio=backgroundToPhotometricRatio,
        )

    @timeMethod
    def detectFootprints(
        self,
        exposure: afwImage.Exposure | afwImage.MultibandExposure,
        doSmooth: bool = True,
        sigma: float | None = None,
        clearMask: bool = True,
        expId: int | None = None,
        background: afwMath.BackgroundList | list[afwMath.BackgroundList] | None = None,
        backgroundToPhotometricRatio: afwImage.Image | None = None,
        factor: float = 1.0,
        factorNeg: float | None = None,
    ) -> pipeBase.Struct:
        """Detect footprints on an exposure.

        Parameters
        ----------
        exposure:
            Exposure to process; the DETECTED{,_NEGATIVE} mask plane will be
            set in-place. May be a single-band ``Exposure`` or a multi-band
            ``MultibandExposure``.
        doSmooth:
            If True, smooth the image before detection using a Gaussian
            of width ``sigma``, or the measured PSF width of ``exposure``.
            Set to False when running on e.g. a pre-convolved image, or a mask
            plane.
        sigma:
            Gaussian sigma of the PSF (pixels), used to grow detections; if
            `None` it is measured from the PSF of the ``exposure``.
        clearMask:
            Clear both DETECTED and DETECTED_NEGATIVE planes before running
            detection.
        expId:
            Unused; retained for compatibility with the base task.
        background:
            Background that was already subtracted from the exposure; will be
            modified in-place if ``reEstimateBackground=True``.
        backgroundToPhotometricRatio:
            Image that a photometrically flattened single visit exposure is
            multiplied by to make it background flattened. Only used, and then
            required, if ``config.reEstimateBackground`` and
            ``config.doApplyFlatBackgroundRatio`` are both `True`. The
            exposure is multiplied by it while the background is fit and
            divided by it again afterwards; the ratio image is not modified.
            A coadd has no such ratio, and the same image is applied to every
            band of a ``MultibandExposure``.
        factor:
            Multiplier for the configured threshold for positive detection
            polarity.
        factorNeg:
            Multiplier for the configured threshold for negative detection
            polarity. If `None`, will be set equal to ``factor`` (i.e. equal
            to the factor used for positive detection polarity).

        Returns
        -------
        results : `lsst.pipe.base.Struct`
            Everything that `SourceDetectionTask.detectFootprints` returns,
            where the thresholds are those of the chi^2 detection image and,
            for a ``MultibandExposure``, ``background`` is a `list` with one
            `lsst.afw.math.BackgroundList` per band. In addition:

            ``peaks``
                The final detections, one row per source; see
                `_mergePeaksAndFootprints` for the columns.
                (`astropy.table.Table`)
            ``candidates``
                The peak candidates, before grouping. (`astropy.table.Table`)
            ``positions``
                The unique candidate positions. (`astropy.table.Table`)
            ``pairs``
                The pairs of positions within the largest link radius.
                (`astropy.table.Table`)
            ``components``
                The connected components of the position graph.
                (`astropy.table.Table`)
            ``significanceMap``
                The map the peaks were found in, for the positive detection
                (or the negative detection if only negative was run), with
                shape ``(n_templates, n_bands + 1, Ny, Nx)`` and in units of
                sigma. The first ``n_bands`` planes are ``detectionImage``
                divided by ``sigma``, and the last is their chi^2 coadd.
                (`numpy.ndarray` or `None`)
            ``detectionImage``
                The filtered planes the peaks were detected in, with shape
                ``(n_templates, n_bands, Ny, Nx)``. (`numpy.ndarray`)
            ``sigma``
                The noise of ``detectionImage``, shaped to broadcast against
                it. (`numpy.ndarray`)

        Raises
        ------
        PsfGenerationError
            Raised if ``sigma`` is `None` and no band has a usable PSF.

        Notes
        -----
        A coadd at the edge of the survey can have too few overlapping inputs
        in a band to build its PSF. If ``sigma`` is `None`, the bands with no
        usable PSF are left out of the detection, so ``detectionImage`` and
        ``significanceMap`` only have the remaining bands. The DETECTED mask
        planes and the background are still updated in every band.
        """
        isMultiband = hasattr(exposure, "bands")
        x0, y0 = exposure.getBBox().getMin()

        # The masked images are views, so setting their mask planes sets them
        # on the caller's exposure. Everything that modifies pixels below works
        # on a copy instead, with the exception of background re-estimation,
        # which is intended to modify the pixels.
        if isMultiband:
            singles = list(cast(afwImage.MultibandExposure, exposure).singles)
        else:
            singles = [cast(afwImage.Exposure, exposure)]
        maskedImages = [single.maskedImage for single in singles]

        if clearMask:
            for maskedImage in maskedImages:
                self.clearMask(maskedImage.getMask())

        psfs = self._getDetectionPsfs(singles, sigma)
        detectionBands = [i for i, psf in enumerate(psfs) if psf is not None]
        if not detectionBands:
            raise PsfGenerationError("Unable to determine PSF to use for detection: no sigma provided")
        isSubset = len(detectionBands) < len(singles)
        if isSubset:
            # Only a MultibandExposure can keep some of its bands.
            bands = cast(afwImage.MultibandExposure, exposure).bands
            self.log.warning(
                "Bands %s have no usable PSF and are not used for detection; detecting on %s.",
                [band for band, psf in zip(bands, psfs) if psf is None],
                [bands[i] for i in detectionBands],
            )
            psfs = [psfs[i] for i in detectionBands]
        bandSigma = [psf.computeShape(psf.getAveragePosition()).getDeterminantRadius() for psf in psfs]
        fwhm = [s*SIGMA_TO_FWHM for s in bandSigma]
        # The widest band sets the growth radius, which is the most
        # conservative choice.
        sigma = max(bandSigma)

        # Instead of calling ``SourceDetectionTask.removeBadPixels``
        # individually for each band, here it is applied to every band at
        # once. Only the image is copied, since it is the only plane the peak
        # detection modifies.
        if isMultiband:
            if isSubset:
                # Indexing with a list copies.
                images = exposure.image.array[detectionBands]
                variance = exposure.variance.array[detectionBands]
                masks = exposure.mask.array[detectionBands]
            else:
                images = exposure.image.array.copy()
                variance = exposure.variance.array
                masks = exposure.mask.array
        else:
            images = exposure.image.array[None].copy()
            variance = exposure.variance.array[None]
            masks = exposure.mask.array[None]
        badPixelMask = maskedImages[0].mask.getPlaneBitMask(self.config.excludeMaskPlanes)
        badPixels = None
        if badPixelMask:
            badPixels = (masks & badPixelMask) > 0
            # Zeroing the flagged pixels keeps the starlet transform finite and
            # bounds its ringing; badPixels then suppresses the peaks that
            # ringing seeds around a bad region. A zeroed pixel adds no noise
            # to the coefficients, which a NaN variance tells detect_peaks.
            images[badPixels] = 0
            variance = np.where(badPixels, np.nan, variance)

        # Find peaks in a compensated filter of the image. The filter is
        # linear, so the negative sources are the peaks of its negation.
        filtered = self._buildDetectionImage(images, variance, fwhm)
        positive = None
        negative = None
        if self.config.thresholdPolarity in ("positive", "both"):
            positive = self._detectPeaks(filtered, (y0, x0), fwhm, badPixels)
        if self.config.thresholdPolarity in ("negative", "both"):
            negative = self._detectPeaks(filtered, (y0, x0), fwhm, badPixels, negate=True)
        if positive is not None and "SAT" in self.config.excludeMaskPlanes:
            # Suppressing the peaks near bad pixels removes a saturated star
            # with no clean band, which the deblender needs a source for.
            saturated = (masks & maskedImages[0].mask.getPlaneBitMask("SAT")) > 0
            positive = scl.detection.add_saturated_peaks(
                positive, saturated, badPixels, filtered.dilationRadius, (y0, x0)
            )

        # Find footprints on the image itself, where extended sources keep the
        # flux that the starlet coefficients suppress.
        footprintResults = self._detectChi2Footprints(
            [maskedImages[i] for i in detectionBands], psfs, doSmooth, factor, factorNeg
        )
        # The backgrounds stay one per band of the exposure, including the
        # bands that were left out of the detection.
        if background is None:
            background = [afwMath.BackgroundList() for _ in maskedImages]
        elif isinstance(background, afwMath.BackgroundList):
            background = [background]
        footprintResults.background = background

        results = self._mergePeaksAndFootprints(exposure, footprintResults, positive, negative)
        results.detectionImage = filtered.image
        results.sigma = filtered.sigma

        # Grow the footprints and set the DETECTED mask planes. The footprints
        # live in a single coordinate system, so growing once is enough; the
        # mask plane is then set on every band.
        self.finalizeFootprints(maskedImages[0].mask, results, sigma, factor=factor, factorNeg=factorNeg)
        for maskedImage in maskedImages[1:]:
            for polarity, maskName in (("positive", "DETECTED"), ("negative", "DETECTED_NEGATIVE")):
                fpSet = getattr(results, polarity)
                if fpSet is not None:
                    fpSet.setMask(maskedImage.mask, maskName)

        if self.config.reEstimateBackground:
            for maskedImage, backgrounds in zip(maskedImages, results.background):
                self.reEstimateBackground(
                    maskedImage,
                    backgrounds,
                    backgroundToPhotometricRatio=backgroundToPhotometricRatio,
                )

        # Drop the unwanted polarity only once every band has had its mask
        # plane set, since the first call clears that polarity from ``results``.
        for maskedImage in maskedImages:
            self.clearUnwantedResults(maskedImage.getMask(), results)

        if not isMultiband:
            results.background = results.background[0]

        return results

    def _getDetectionPsfs(
        self,
        singles: list[afwImage.Exposure],
        sigma: float | None,
    ) -> list[afwDet.GaussianPsf | None]:
        """Build the Gaussian PSF to convolve each band with.

        Parameters
        ----------
        singles:
            The single-band exposures to measure the PSF from.
        sigma:
            Gaussian sigma of the PSF (pixels); if `None` it is measured from
            each exposure's own PSF.

        Returns
        -------
        psfs:
            One PSF per band, in band order, with `None` for a band that has
            no PSF, or whose PSF has no finite width, when ``sigma`` is `None`.

        Notes
        -----
        The chi^2 coadd weights each band by the variance of its own matched
        filter, so each band is correlated with its own PSF.
        See Lupton, chi^2 coadds, equation 1.16.
        """
        psfs = []
        for single in singles:
            bandSigma = sigma
            if bandSigma is None:
                psf = single.getPsf()
                if psf is not None:
                    bandSigma = psf.computeShape(psf.getAveragePosition()).getDeterminantRadius()
                if bandSigma is None or not np.isfinite(bandSigma):
                    psfs.append(None)
                    continue
                # A Gaussian narrower than a pixel is not representable on the
                # pixel grid.
                bandSigma = max(bandSigma, 1.0)
            psfs.append(self.getPsf(single, sigma=bandSigma))
        return psfs

    def _buildDetectionImage(
        self,
        images: np.ndarray,
        variance: np.ndarray,
        fwhm: list[float],
    ) -> pipeBase.Struct:
        """Filter the images with the configured compensated filter.

        Parameters
        ----------
        images:
            The images to detect on, with shape ``(n_bands, Ny, Nx)``.
        variance:
            The per-pixel variance, with the same shape as ``images``.
        fwhm:
            The PSF full width at half maximum of each band, in pixels.

        Returns
        -------
        filtered : `lsst.pipe.base.Struct`
            A `~lsst.pipe.base.Struct` containing:

            ``image``
                The filtered planes to search for peaks, with shape
                ``(n_templates, n_bands, Ny, Nx)``. (`numpy.ndarray`)
            ``sigma``
                The noise of ``image``, shaped to broadcast against it.
                (`numpy.ndarray`)
            ``linkRadius``
                The radius in pixels within which peaks of different planes
                are merged, one per template. (`numpy.ndarray`)
            ``kernelFwhm``
                The full width at half maximum of a point source in each
                plane, with shape ``(n_templates, n_bands)``.
                (`numpy.ndarray`)
            ``dilationRadius``
                The radius in pixels by which the bad pixel mask is grown,
                one per template. (`numpy.ndarray`)
        """
        varianceMode = VARIANCE_MODE[self.config.thresholdType]
        bandFwhm = np.asarray(fwhm, dtype=float)
        peakFilter = self.config.peakFilter
        templates = []
        if peakFilter in ("starlet", "both"):
            firstScale = self.config.firstScale
            # A starlet scale does not depend on the coarser ones, so "both"
            # only transforms as far as the scale it uses.
            nScales = self.config.starletScales if peakFilter == "starlet" else firstScale + 1
            starlets, sigma = scl.detection.build_detection_starlets(
                images,
                variance,
                scales=nScales,
                generation=self.config.generation,
                variance_mode=varianceMode,
            )
            # The last plane is the coarse residual, which is not a
            # compensated filter.
            scales = np.arange(firstScale, len(starlets) - 1)
            templates.append(pipeBase.Struct(
                image=starlets[scales],
                sigma=sigma[scales],
                linkRadius=scl.detection.starlet_link_radius(scales, bandFwhm.max()),
                kernelFwhm=scl.detection.starlet_kernel_fwhm(bandFwhm[None, :], scales[:, None]),
                # The starlet kernel doubles in width with each scale, and
                # its ringing with it.
                dilationRadius=self.config.badPixelDilation*2.0**(scales - firstScale),
            ))
        if peakFilter in ("compensatedPsf", "both"):
            image, sigma = scl.detection.build_compensated_gaussians(
                images,
                variance,
                psf_sigma=bandFwhm/SIGMA_TO_FWHM,
                truncate=0.5*self.config.nSigmaForKernel,
                variance_mode=varianceMode,
            )
            templates.append(pipeBase.Struct(
                image=image,
                sigma=sigma,
                linkRadius=np.array([bandFwhm.max()]),
                # A point source in the filtered image is the PSF convolved
                # with itself, less a broader and fainter copy.
                kernelFwhm=np.sqrt(2.0)*bandFwhm[None, :],
                dilationRadius=np.array([self.config.badPixelDilation]),
            ))
        return pipeBase.Struct(**{
            name: np.concatenate([getattr(template, name) for template in templates])
            for name in ("image", "sigma", "linkRadius", "kernelFwhm", "dilationRadius")
        })

    def _detectPeaks(
        self,
        filtered: pipeBase.Struct,
        origin: tuple[int, int],
        fwhm: list[float],
        badPixels: np.ndarray | None = None,
        negate: bool = False,
    ) -> scl.detection.PeakDetectionResult:
        """Run the scarlet lite peak detection on a filtered image.

        Parameters
        ----------
        filtered:
            The filtered image and its description, from
            `_buildDetectionImage`.
        origin:
            The ``(y, x)`` location of the lower corner of the images.
        fwhm:
            The PSF full width at half maximum of each band, in pixels.
        badPixels:
            Per-band boolean mask with shape ``(n_bands, Ny, Nx)``, `True`
            where a band is bad. Peaks near a bad region are suppressed in the
            bands that flag it. `None` disables the suppression.
        negate:
            Detect on the negated image, to find negative sources.

        Returns
        -------
        result:
            The detected peaks and the intermediate detection products.
        """
        return scl.detection.detect_peaks(
            detection_image=-filtered.image if negate else filtered.image,
            sigma=filtered.sigma,
            origin=origin,
            min_separation=None,
            min_area=self.config.minPixels,
            peak_thresh=self.config.peakThreshold,
            footprint_thresh=self.config.filterThreshold,
            psf_fwhm=fwhm,
            kappa=self.config.saddleThreshold,
            bad_pixel_mask=badPixels,
            dilation_radius=filtered.dilationRadius,
            link_radius=filtered.linkRadius,
            kernel_fwhm=filtered.kernelFwhm,
            structure_thresh=self.config.structureThreshold,
        )

    def removeBadPixels(self, middle: afwImage.MaskedImage) -> None:
        """Set the flagged pixels of a convolved band to zero, except for the
        saturated ones.

        Parameters
        ----------
        middle:
            The convolved masked image of a single band, modified in place.

        Notes
        -----
        Convolution spreads the mask, so zeroing the saturated pixels would
        cut a hole in the footprint of a star that is wider than its
        saturated core, and its peak would fall outside of every footprint.
        """
        planes = [plane for plane in self.config.excludeMaskPlanes if plane != "SAT"]
        badPixels = (middle.mask.array & middle.mask.getPlaneBitMask(planes)) > 0
        middle.image.array[badPixels] = 0

    def _bandNoise(self, convolvedImage: afwImage.MaskedImage) -> np.ndarray | float:
        """Measure the noise of one convolved band.

        Parameters
        ----------
        convolvedImage:
            The convolved masked image of a single band.

        Returns
        -------
        noise:
            The standard deviation to divide the band by, per pixel for
            ``thresholdType="pixel_stdev"`` and a single value for
            ``thresholdType="stdev"``.
        """
        if self.config.thresholdType == "pixel_stdev":
            return np.sqrt(convolvedImage.variance.array)
        # The median has to skip the pixels with no usable variance, which
        # would otherwise drag it to zero over a region with no data.
        statsControl = afwMath.StatisticsControl()
        statsControl.setAndMask(convolvedImage.mask.getPlaneBitMask(self.config.statsMask))
        statistics = afwMath.makeStatistics(convolvedImage.variance, convolvedImage.mask,
                                            afwMath.MEDIAN, statsControl)
        return np.sqrt(statistics.getValue(afwMath.MEDIAN))

    def _standardizeBands(self, convolvedImages: list[afwImage.MaskedImage]) -> np.ndarray:
        """Divide each convolved band by the noise of its own matched filter.

        Parameters
        ----------
        convolvedImages:
            The convolved masked images, one per band, all sharing a bounding
            box.

        Returns
        -------
        standardized:
            The per-band planes, with shape ``(nBands, Ny, Nx)``, each in
            units of its own noise. A pixel whose noise is zero or NaN is set
            to zero, so that it adds nothing to the coadd.
        """
        standardized = np.zeros((len(convolvedImages),) + convolvedImages[0].image.array.shape,
                                dtype=np.float32)
        for index, convolvedImage in enumerate(convolvedImages):
            # A pixel with no variance carries no information, and dividing
            # by it would spread NaN across the whole coadd.
            noise = self._bandNoise(convolvedImage)
            np.divide(convolvedImage.image.array, noise, out=standardized[index], where=noise > 0)
        return standardized

    @staticmethod
    def _assembleChi2Image(
        convolvedImages: list[afwImage.MaskedImage],
        standardized: np.ndarray,
    ) -> afwImage.MaskedImage:
        """Coadd the standardized bands into a chi^2 detection image.

        Parameters
        ----------
        convolvedImages:
            The convolved masked images the standardized bands came from, which
            supply the bounding box and the mask planes.
        standardized:
            The per-band planes from `_standardizeBands`, negated to detect
            negative sources.

        Returns
        -------
        chi2Image:
            The coadd, in units of Gaussian sigma, with the union of the
            per-band masks.

        Notes
        -----
        `lsst.scarlet.lite.detection.build_chi2_significance` clips the per-band
        planes at zero before it adds them and maps the result to sigma. Only
        the upper tail of the coadd is calibrated, which is all that a
        positive threshold uses.

        The coadd is a significance, not a flux, so it has no variance and
        that plane is left empty. It is a `~lsst.afw.image.MaskedImage` to
        match the ``middle`` of the base task, which `makeThreshold` and
        `_insertPeaks` receive, and to carry the mask that `_fillSaturated`
        reads.
        """
        chi2Image = afwImage.MaskedImageF(convolvedImages[0].getBBox())
        for convolvedImage in convolvedImages:
            chi2Image.mask.array |= convolvedImage.mask.array
        chi2Image.image.array[:] = scl.detection.build_chi2_significance(standardized)
        return chi2Image

    def _fillSaturated(
        self,
        chi2Image: afwImage.MaskedImage,
        convolvedImages: list[afwImage.MaskedImage],
        threshold: float,
    ) -> None:
        """Raise the saturated regions of a chi^2 image above the threshold.

        Parameters
        ----------
        chi2Image:
            The chi^2 coadd, modified in place.
        convolvedImages:
            The convolved masked images the coadd was built from.
        threshold:
            The detection threshold, in the units of ``chi2Image``.

        Notes
        -----
        A saturated core with no data has no flux in the coadd, but the peak
        that `lsst.scarlet.lite.detection.add_saturated_peaks` places there
        needs a footprint. The pixels are selected like the regions of that
        function: every band is unusable and at least one is saturated.
        """
        if "SAT" not in self.config.excludeMaskPlanes:
            return
        mask = chi2Image.mask
        excluded = mask.getPlaneBitMask(self.config.excludeMaskPlanes)
        unusable = np.all([(image.mask.array & excluded) > 0 for image in convolvedImages], axis=0)
        saturated = (mask.array & mask.getPlaneBitMask("SAT")) > 0
        fill = saturated & unusable & ~(chi2Image.image.array > threshold)
        chi2Image.image.array[fill] = np.nextafter(np.float32(threshold), np.float32(np.inf))

    def makeThreshold(
        self,
        image: afwImage.MaskedImage,
        thresholdParity: str,
        factor: float = 1.0,
    ) -> afwDet.Threshold:
        """Make the threshold to apply to a chi^2 detection image.

        Parameters
        ----------
        image:
            Unused; the threshold does not depend on the image.
        thresholdParity:
            One of "positive" or "negative", to set the kind of fluctuations
            the threshold will detect.
        factor:
            Factor by which to multiply the configured detection threshold.

        Returns
        -------
        threshold:
            Detection threshold.

        Notes
        -----
        The bands are divided by their noise in `_standardizeBands`, so by the
        time the chi^2 coadd exists it is already in the units that
        ``config.thresholdType`` names and the threshold is applied to it
        directly. The base task instead divides here, because it thresholds an
        image in counts.
        """
        threshold = afwDet.createThreshold(self.config.thresholdValue*factor, "value",
                                           thresholdParity != "negative")
        threshold.setIncludeMultiplier(self.config.includeThresholdMultiplier)
        self.log.debug("Detection threshold: %s", threshold)
        return threshold

    def applyThreshold(
        self,
        middle: afwImage.MaskedImage | list[afwImage.MaskedImage],
        bbox: geom.Box2I,
        factor: float = 1.0,
        factorNeg: float | None = None,
    ) -> pipeBase.Struct:
        r"""Threshold the chi^2 coadd of the convolved bands.

        Parameters
        ----------
        middle:
            The convolved masked images to coadd, one per band, all sharing a
            bounding box. A single masked image is treated as one band.
        bbox:
            Bounding box of the unconvolved image, which the returned
            `~lsst.afw.detection.FootprintSet`\ s take as their region.
        factor:
            Multiplier for the configured threshold.
        factorNeg:
            Multiplier for the configured threshold for negative detection
            polarity. If `None`, will be set equal to ``factor``.

        Returns
        -------
        results : `lsst.pipe.base.Struct`
            A `~lsst.pipe.base.Struct` containing:

            ``positive``
                Positive polarity footprints.
                (`lsst.afw.detection.FootprintSet` or `None`)
            ``negative``
                Negative polarity footprints.
                (`lsst.afw.detection.FootprintSet` or `None`)
            ``factor``
                Multiplication factor applied to the configured threshold
                for positive detection polarity. (`float`)
            ``factorNeg``
                Multiplication factor applied to the configured threshold
                for negative detection polarity. (`float`)
            ``positiveThreshold``
                Threshold used for positive detection polarity.
                (`lsst.afw.detection.Threshold` or `None`)
            ``negativeThreshold``
                Threshold used for negative detection polarity.
                (`lsst.afw.detection.Threshold` or `None`)
            ``positiveImage``
                Coadded image used for positive detection polarity.
                (`lsst.afw.image.MaskedImage` or `None`)
            ``negativeImage``
                Coadded image used for negative detection polarity.
                (`lsst.afw.image.MaskedImage` or `None`)

        Notes
        -----
        A chi^2 coadd is clipped at zero, so it has no negative side and each
        polarity needs a coadd of its own: the negative detections are the
        positive detections of the coadd built from the negated bands. Both
        are therefore thresholded on their positive side.
        """
        if factorNeg is None:
            factorNeg = factor
        self.log.info("Threshold scaling factor for positive detections is: %.3f. For negative "
                      "detections it is: %.3f", factor, factorNeg)
        convolvedImages = list(middle) if isinstance(middle, (list, tuple)) else [middle]
        results = pipeBase.Struct(
            positive=None,
            negative=None,
            factor=factor,
            factorNeg=factorNeg,
            positiveThreshold=None,
            negativeThreshold=None,
            positiveImage=None,
            negativeImage=None,
        )

        # Both polarities coadd the same standardized bands, so the negative
        # pass negates them in place rather than building them again.
        standardized = self._standardizeBands(convolvedImages)
        for polarity, maskName, polarityFactor in (("positive", "DETECTED", factor),
                                                   ("negative", "DETECTED_NEGATIVE", factorNeg)):
            if (not self.config.reEstimateBackground
                    and self.config.thresholdPolarity not in (polarity, "both")):
                continue
            if polarity == "negative":
                np.negative(standardized, out=standardized)
            image = self._assembleChi2Image(convolvedImages, standardized)
            threshold = self.makeThreshold(image, "positive", factor=polarityFactor)
            if polarity == "positive":
                self._fillSaturated(image, convolvedImages, threshold.getValue())
            footprints = afwDet.FootprintSet(image, threshold, maskName, self.config.minPixels)
            footprints.setRegion(bbox)
            setattr(results, polarity, footprints)
            setattr(results, polarity + "Threshold", threshold)
            setattr(results, polarity + "Image", image)
        return results

    def _detectChi2Footprints(
        self,
        maskedImages: list[afwImage.MaskedImage],
        psfs: list[afwDet.GaussianPsf],
        doSmooth: bool = True,
        factor: float = 1.0,
        factorNeg: float | None = None,
    ) -> pipeBase.Struct:
        r"""Convolve each band and threshold their chi^2 coadd.

        Parameters
        ----------
        maskedImages:
            The masked images to detect footprints on, one per band.
        psfs:
            The PSF to convolve each band with, in band order.
        doSmooth:
            Whether to convolve before detection.
        factor:
            The multiplication factor applied to the positive threshold.
        factorNeg:
            The multiplication factor applied to the negative threshold.

        Returns
        -------
        results: `lsst.pipe.base.Struct`
            What `applyThreshold` returns.
        """
        bbox = maskedImages[0].getBBox()
        convolvedImages = []
        for maskedImage, psf in zip(maskedImages, psfs):
            middle = self.convolveImage(maskedImage, psf, doSmooth=doSmooth).middle
            self.removeBadPixels(middle)
            convolvedImages.append(middle)

        # A wider PSF loses a wider border to the convolution, so the bands can
        # come back different sizes. The coadd is defined where all of them are.
        common = geom.Box2I(convolvedImages[0].getBBox())
        for middle in convolvedImages[1:]:
            common.clip(middle.getBBox())
        if any(middle.getBBox() != common for middle in convolvedImages):
            convolvedImages = [middle.Factory(middle, common, afwImage.PARENT, False)
                               for middle in convolvedImages]

        return self.applyThreshold(convolvedImages, bbox, factor=factor, factorNeg=factorNeg)

    def _mergePeaksAndFootprints(
        self,
        exposure: afwImage.Exposure | afwImage.MultibandExposure,
        footprintResults: pipeBase.Struct,
        positive: scl.detection.PeakDetectionResult | None = None,
        negative: scl.detection.PeakDetectionResult | None = None,
    ) -> pipeBase.Struct:
        """Convert scarlet detection results into an afw detection Struct.

        Parameters
        ----------
        exposure:
            The exposure detection was run on, used for the footprint region.
        footprintResults:
            The footprints detected on the chi^2 image, from
            `_detectChi2Footprints`.
        positive:
            The positive polarity detection result.
        negative:
            The negative polarity detection result.

        Returns
        -------
        results : `lsst.pipe.base.Struct`
            A `~lsst.pipe.base.Struct` containing:

            ``positive``
                Positive polarity footprints.
                (`lsst.afw.detection.FootprintSet` or `None`)
            ``negative``
                Negative polarity footprints.
                (`lsst.afw.detection.FootprintSet` or `None`)
            ``factor``
                Multiplication factor applied to the positive threshold.
                (`float`)
            ``factorNeg``
                Multiplication factor applied to the negative threshold.
                (`float`)
            ``positiveThreshold``
                Threshold applied to the chi^2 image of the positive polarity.
                (`lsst.afw.detection.Threshold` or `None`)
            ``negativeThreshold``
                Threshold applied to the chi^2 image of the negated bands.
                (`lsst.afw.detection.Threshold` or `None`)
            ``background``
                One `lsst.afw.math.BackgroundList` per band, to be filled by
                `reEstimateBackground`. (`list`)
            ``peaks``
                The final detections, one row per source, with a ``polarity``
                column and a ``footprint`` column indexing the footprint the
                peak was placed in, ``-1`` for a peak that fell outside every
                footprint. The ``structure_id`` and ``structure_peaks``
                columns label peaks that are likely pieces of a larger
                structure; see `lsst.scarlet.lite.detection.find_structures`.
                The ``saturated`` column flags the peaks that were added for
                saturated stars with no clean band; see
                `lsst.scarlet.lite.detection.add_saturated_peaks`.
                (`astropy.table.Table`)
            ``candidates``
                The peak candidates, before grouping, with a ``polarity``
                column. (`astropy.table.Table`)
            ``positions``
                The unique candidate positions, with a ``polarity`` column.
                (`astropy.table.Table`)
            ``pairs``
                The pairs of positions within the largest link radius, with a
                ``polarity`` column. (`astropy.table.Table`)
            ``components``
                The connected components of the position graph, with a
                ``polarity`` column. (`astropy.table.Table`)
            ``significanceMap``
                The map the peaks were found in, for the positive detection
                (or the negative detection if only negative was run), with
                shape ``(n_templates, n_bands + 1, Ny, Nx)`` and in units of
                sigma. The first ``n_bands`` planes are ``detectionImage``
                divided by ``sigma``, and the last is their chi^2 coadd.
                (`numpy.ndarray` or `None`)
        """
        bbox = exposure.getBBox()
        # The peak tables record which footprint each peak landed in, so the
        # footprint sets have to be built before the tables are joined.
        positiveFootprints = self._insertPeaks(positive, footprintResults.positive,
                                               footprintResults.positiveImage, bbox)
        negativeFootprints = self._insertPeaks(negative, footprintResults.negative,
                                               footprintResults.negativeImage, bbox)
        results = pipeBase.Struct(
            positive=positiveFootprints,
            negative=negativeFootprints,
            factor=footprintResults.factor,
            factorNeg=footprintResults.factorNeg,
            positiveThreshold=footprintResults.positiveThreshold,
            negativeThreshold=footprintResults.negativeThreshold,
            background=footprintResults.background,
            peaks=self._joinPolarities(positive, negative, "peaks"),
            candidates=self._joinPolarities(positive, negative, "candidates"),
            positions=self._joinPolarities(positive, negative, "positions"),
            pairs=self._joinPolarities(positive, negative, "pairs"),
            components=self._joinPolarities(positive, negative, "components"),
        )
        primary = positive if positive is not None else negative
        results.significanceMap = primary.significance_map if primary is not None else None
        return results

    def _insertPeaks(
        self,
        result: scl.detection.PeakDetectionResult | None,
        footprintSet: afwDet.FootprintSet | None,
        detectionImage: afwImage.MaskedImage | None,
        bbox: geom.Box2I,
    ) -> afwDet.FootprintSet | None:
        """Place the starlet peaks into the footprints that contain them.

        Parameters
        ----------
        result:
            The scarlet detection result holding the peaks, or `None` if this
            polarity was not detected.
        footprintSet:
            The footprints detected on the chi^2 image for this polarity. Their
            own peaks, found by `lsst.afw.detection.FootprintSet` on the way
            in, are discarded in favor of the starlet peaks.
        detectionImage:
            The chi^2 image the footprints were detected on, which supplies
            each peak's ``peakValue``.
        bbox:
            The region the footprints were detected in.

        Returns
        -------
        footprintSet:
            The footprints that hold at least one peak, brightest peak first,
            or `None` if any input is `None`.

        Notes
        -----
        A peak's ``peakValue`` is read off the detection image, as
        `lsst.afw.detection.FootprintSet` does, rather than carried over from
        the starlet significance map the peak was found in. The two are
        different images, and the peak ordering within a footprint has to
        follow the image the footprint came from. The starlet significance
        stays available as ``peak_sigma`` in the output peak table.

        ``result.peaks["footprint"]`` is overwritten with the index of the
        footprint each peak was placed in, and set to ``-1`` for a peak that
        fell outside every footprint. Those peaks reach the output table but no
        footprint, so a detection is never silently dropped.

        A footprint with no peak in it is dropped. The chi^2 threshold sits
        well below the peak threshold, so such footprints are mostly noise, and
        a parent with no peak is of no use to the deblender in any case.
        """
        if result is None or footprintSet is None or detectionImage is None:
            return None

        peaks = result.peaks
        footprints = footprintSet.getFootprints()
        merged = afwDet.FootprintSet(bbox)
        if len(peaks) == 0 or len(footprints) == 0:
            peaks["footprint"] = -1
            return merged

        # Label every footprint's pixels with its index, so that each peak can
        # be looked up in one pass rather than tested against every footprint.
        # The peaks come from the full exposure, but the detection image loses
        # a border to the convolution, so they are not all inside it.
        imageBBox = detectionImage.getBBox()
        x0, y0 = imageBBox.getMin()
        width, height = imageBBox.getDimensions()
        column = peaks["x"] - x0
        row = peaks["y"] - y0
        inside = (column >= 0) & (column < width) & (row >= 0) & (row < height)

        labels = afwImage.ImageI(imageBBox)
        for index, footprint in enumerate(footprints):
            footprint.spans.setImage(labels, index + 1, doClip=True)
        labelOf = np.full(len(peaks), -1, dtype=int)
        labelOf[inside] = labels.array[row[inside], column[inside]] - 1
        peakValue = np.zeros(len(peaks), dtype=float)
        peakValue[inside] = detectionImage.image.array[row[inside], column[inside]]

        # Brightest first within a footprint, matching the afw convention.
        order = np.lexsort((-peakValue, labelOf))
        kept: list[afwDet.Footprint] = []
        footprintOf = np.full(len(peaks), -1, dtype=peaks["footprint"].dtype)
        current = -1
        for index in order:
            label = labelOf[index]
            if label < 0:
                continue
            if label != current:
                footprints[label].getPeaks().clear()
                kept.append(footprints[label])
                current = label
            footprintOf[index] = len(kept) - 1
            kept[-1].addPeak(int(peaks["x"][index]), int(peaks["y"][index]), float(peakValue[index]))
        peaks["footprint"] = footprintOf

        nMissed = int(np.sum(peaks["saturated"] & (footprintOf < 0)))
        if nMissed > 0:
            self.log.warning("%d saturated peaks are outside of every footprint", nMissed)

        merged.setFootprints(kept)
        self.log.info("Merged %d of %d peaks into %d of %d chi^2 footprints",
                      int(np.sum(footprintOf >= 0)), len(peaks), len(kept), len(footprints))
        return merged

    @staticmethod
    def _joinPolarities(
        positive: scl.detection.PeakDetectionResult | None,
        negative: scl.detection.PeakDetectionResult | None,
        attr: str,
    ) -> Table:
        """Join a structured-array product across detection polarities.

        Parameters
        ----------
        positive:
            The positive polarity detection result.
        negative:
            The negative polarity detection result.
        attr:
            The name of the structured-array attribute to join (``peaks``,
            ``candidates``, ``positions``, ``pairs`` or ``components``).

        Returns
        -------
        joined:
            The concatenated rows as an `astropy.table.Table` with an added
            ``polarity`` column (``1`` for positive, ``-1`` for negative), and
            the detection settings in its ``meta``. Row indices such as
            ``candidates["position"]`` count within a polarity.

        Raises
        ------
        ValueError
            Raised if neither result is set.
        """
        arrays = []
        for result, polarity in ((positive, 1), (negative, -1)):
            if result is None:
                continue
            array = getattr(result, attr)
            array = rfn.append_fields(
                array, "polarity", np.full(len(array), polarity, dtype=np.int32), usemask=False
            )
            arrays.append(array)
        if not arrays:
            # A polarity that ran and found nothing still has its columns, so
            # there is no table to build without either result.
            raise ValueError(f"No detection result to build the {attr} table from")
        # Both polarities are detected with the same settings.
        primary = positive if positive is not None else negative
        if len(arrays) == 1:
            return Table(arrays[0], meta=primary.metadata)
        return Table(np.concatenate(arrays), meta=primary.metadata)

    def applyTempLocalBackground(self, exposure, middle, results):
        raise NotImplementedError("applyTempLocalBackground is not used in MultiResolutionDetectionTask")

    def setPeakSignificance(self, exposure, footprints, threshold, negative=False):
        raise NotImplementedError("setPeakSignificance is not used in MultiResolutionDetectionTask")

    def updatePeaks(self, fpSet, image, threshold):
        raise NotImplementedError("updatePeaks is not used in MultiResolutionDetectionTask")

    @contextmanager
    def tempWideBackgroundContext(self, exposure):
        raise NotImplementedError("tempWideBackgroundContext is not used in MultiResolutionDetectionTask")
