
from boss_drp.utils.tqdm import progress as tqdm

from pydl.pydlutils import yanny
from astropy.table import Table
import fitsio
import matplotlib.pyplot as plt
import matplotlib
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
from matplotlib.colors import Normalize
import numpy as np
from pathlib import Path
from glob import glob
from os import getenv

class InvalidObservatoryError(ValueError):
    """Raised when an unsupported observatory is specified."""
    pass


def verify_redblue(
    topdir: str,
    run2d: str,
    obs: str,
    mjd: str | None = None,
    results: Table | None = None,
    plot: bool = False,
    write: bool = False,
    get_bad_mjds: bool = False
) -> Table | list[int]:
    """
    Measure red and blue camera trace offsets relative to trace flats.

    For each trace calibration plan, compare the fiber trace positions
    measured from arc exposures (spTraceTab) against the reference trace
    positions measured from trace-flat exposures (spTraceFlat).

    The mean difference between the arc and flat trace positions is
    calculated independently for the red and blue cameras. Their
    difference provides a measure of the relative red-blue trace
    displacement.

    Results can be accumulated across multiple MJDs, plotted for
    quality assurance, and written to a FITS table.

    Parameters
    ----------
    topdir : str
        Root directory containing the BOSS spectroscopic reductions.
    run2d : str
        Name of the 2D reduction version,
    obs : str
        Observatory identifier, either 'APO' or 'LCO', case-insensitive.
    mjd : str or None, optional
        Modified Julian Date to process. If None, all available MJDs
        are searched using a five-character wildcard.
    results : astropy.table.Table or None, optional
        Existing table to which new measurements will be appended.
        If None, an empty table is initialized with the columns:

        - frame : str
            Arc exposure frame identifier.
        - red_offset : float
            Mean red-camera arc-minus-flat trace displacement.
        - blue_offset : float
            Mean blue-camera arc-minus-flat trace displacement.
        - red_blue : float
            Difference between red and blue offsets.
        - mjd : int
            Modified Julian Date of the exposure.

        Offsets are expressed in detector pixels.

    plot : bool, optional
        If True, generate a diagnostic PNG showing the distribution
        and temporal evolution of trace offsets. Default is False.

    write : bool, optional
        If True, write the results to a FITS binary table with
        extension name 'TraceOff'. Existing files are overwritten.
        Default is False.

    get_bad_mjds : bool, optional
        If True, return the list of bad MJDs rather then the full results table

    Returns
    -------
    results : astropy.table.Table or list[int]
        If ``get_bad_mjds`` is False (default), returns a table
        containing the measured offsets for all successfully processed
        arc exposures. If an existing ``results`` table was supplied,
        it is modified in place and returned.

        If ``get_bad_mjds`` is True, returns a list of MJDs for
        exposures that failed processing.

    Notes
    -----
    Trace offsets are calculated as::

        red_offset = mean(red_arc_trace - red_flat_trace)
        blue_offset = mean(blue_arc_trace - blue_flat_trace)

        red_blue = red_offset - blue_offset

    The means are taken over all elements of the trace position arrays.

    Missing trace-flat or trace-table files cause the corresponding
    plan or arc exposure to be skipped.

    A red-blue difference exceeding +/-2.5 pixels is considered
    outside the QA threshold used by ``plot_offset``. This threshold
    is diagnostic only; measurements are not filtered from the table.

    Examples
    --------
    >>> results = verify_redblue(
    ...     topdir="/path/to/redux",
    ...     run2d="daily",
    ...     obs="APO",
    ...     mjd="61100",
    ...     plot=True,
    ... )
    """

    if topdir is None:
        topdir = getenv('BOSS_SPECTRO_REDUX')
    if run2d is None:
        run2d = getenv("RUN2D")

    # Initialize the output table if no existing results were supplied.
    if results is None:
        results = Table(
            names=['frame', 'red_offset', 'blue_offset', 'red_blue', 'mjd'],
            dtype=['str', np.float64, np.float64, np.float64, np.int32],
        )

    # Search all MJDs when a specific observing date is not provided.
    if mjd is None:
        mjd = '?????'

    # Normalize the observatory name and select the spectrograph ID.
    obs = obs.upper()

    if obs not in {'APO', 'LCO'}:
        raise InvalidObservatoryError(
            f"Invalid observatory {obs!r}. Expected 'APO' or 'LCO'."
        )

    id = 2 if obs == 'LCO' else 1

    # Construct the trace calibration directory and plan-file template.
    trace_dir = Path(topdir) / '{run2d}' / 'trace' / '{mjd}'
    template = trace_dir / 'spPlanTrace-{mjd}_{obs}.par'

    # Find trace calibration plans matching the requested MJD(s).
    plans_ = glob(str(template).format(mjd=mjd, obs=obs, run2d=run2d))

    for planf in tqdm(plans_):

        # Read the exposure table from the trace calibration plan.
        plan = yanny.read_table_yanny(planf, 'SPEXP')
        plan.convert_bytestring_to_unicode()

        # Identify the trace-flat exposure used as the reference.
        # The frame number is extracted from the first camera filename.
        tracef = (
            plan[plan['flavor'] == 'TRACEFLAT'][0]['name'][0]
            .split('-')[-1]
            .split('.')[0]
        )

        # Retain only arc exposures for comparison with the trace flat.
        plan = plan[plan['flavor'] == 'arc']

        # Filename substitutions shared by the calibration products.
        args = dict(
            frame=tracef,
            run2d=run2d,
            id=id,
            mjd=plan.meta['MJD'],
        )

        # -------------------------------------------------------------
        # Load reference trace positions from the red trace-flat file.
        # -------------------------------------------------------------
        args['br'] = 'r'
        _path = Path(
            str(trace_dir / 'spTraceFlat-{br}{id}-{frame}.fits.gz')
            .format(**args)
        )

        if not _path.exists():
            continue

        # Extension 5 contains the reference trace position array.
        with fitsio.FITS(str(_path)) as st:
            traceflat_r = st[5].read()

        # -------------------------------------------------------------
        # Load reference trace positions from the blue trace-flat file.
        # -------------------------------------------------------------
        args['br'] = 'b'
        _path = Path(
            str(trace_dir / 'spTraceFlat-{br}{id}-{frame}.fits.gz')
            .format(**args)
        )

        if not _path.exists():
            continue

        with fitsio.FITS(str(_path)) as st:
            traceflat_b = st[5].read()

        # -------------------------------------------------------------
        # Process each arc exposure listed in the calibration plan.
        # -------------------------------------------------------------
        for frame in [
            x.split('-')[-1].split('.')[0]
            for x in plan['name'].data[:, 0]
        ]:
            args['frame'] = frame

            # Read the red-camera arc trace positions.
            args['br'] = 'r'
            _path = Path(
                str(trace_dir / 'spTraceTab-{br}{id}-{frame}.fits')
                .format(**args)
            )

            if not _path.exists():
                continue

            with fitsio.FITS(str(_path)) as st:
                tracetab = st[0].read()

            # Mean red arc-minus-flat trace displacement in pixels.
            red_off = np.mean(tracetab - traceflat_r)

            # Read the blue-camera arc trace positions.
            args['br'] = 'b'
            _path = Path(
                str(trace_dir / 'spTraceTab-{br}{id}-{frame}.fits')
                .format(**args)
            )

            if not _path.exists():
                continue

            with fitsio.FITS(str(_path)) as st:
                tracetab = st[0].read()

            # Mean blue arc-minus-flat trace displacement in pixels.
            blue_off = np.mean(tracetab - traceflat_b)

            # Record both absolute offsets and their relative difference.
            results.add_row([
                frame,
                red_off,
                blue_off,
                red_off - blue_off,
                int(plan.meta['MJD']),
            ])

    # -------------------------------------------------------------
    # Generate trace-offset quality-assurance plots.
    # -------------------------------------------------------------
    if plot:
        if mjd == '?????':
            # Combined plot for all available MJDs.
            filename = (
                Path(topdir) / run2d / 'trace'
                / f'spTraceOffset_{obs}.png'
            )
            plot_offset(results, filename, obs)

            # per-MJD plots
            for group in results.group_by('mjd').groups:
                tmjd = group['mjd'][0]
                tfn = (
                    Path(str(trace_dir).format(mjd=tmjd, run2d=run2d))
                    / f'spTraceOffset_{obs}-{tmjd}.png'
                )
                plot_offset(group, tfn, obs)

        else:
            # Plot for a single requested MJD.
            filename = (
                Path(str(trace_dir).format(mjd=mjd, run2d=run2d))
                / f'spTraceOffset_{obs}-{mjd}.png'
            )
            plot_offset(results, filename, obs)

    # Write the measurements as a FITS table.
    if write:
        if mjd == '?????':
            # Combined save file for all available MJDs.
            filename = (
                Path(topdir) / run2d / 'trace'
                / f'spTraceOffset_{obs}.fits'
            )
        else:
            filename = (
                Path(str(trace_dir).format(mjd=mjd, run2d=run2d))
                / f'spTraceOffset_{obs}-{mjd}.fits'
            )
        fitsio.write(
            filename,
            results.as_array(),
            extname='TraceOff',
            clobber=True,
        )

    if  get_bad_mjds:
        bad = results[(results['red_blue'] > 2.5) | (results['red_blue'] < -2.5)]
        return np.unique(bad['mjd'])
    return results


def plot_offset(results: Table, filename: str | Path, obs: str) -> None:
    """
    Generate a diagnostic summary of red and blue trace offsets.

    Creates a five-panel quality-assurance figure showing the
    distribution of relative red-blue offsets, their evolution with
    observing date, and the individual red and blue camera offsets.

    The figure includes reference positions at 0 and +/-6.7 pixels
    and a red-blue offset acceptance threshold of +/-2.5 pixels.

    Parameters
    ----------
    results : astropy.table.Table
        Table of trace-offset measurements containing the columns
        'red_offset', 'blue_offset', 'red_blue', and 'mjd'.

        All offsets are expected to be in detector pixels.

    filename : str or pathlib.Path
        Output filename for the diagnostic figure, typically a PNG.

    Returns
    -------
    None
        The figure is saved to ``filename`` and closed.

    Notes
    -----
    The figure contains five diagnostic panels:

    1. Histogram of the relative red-blue offsets.
    2. Red-blue offset as a function of MJD.
    3. Red versus blue offsets, colored by MJD.
    4. Histogram of blue-camera offsets.
    5. Histogram of red-camera offsets.

    The fraction of measurements with an absolute red-blue offset
    greater than 2.5 pixels is displayed in the figure title.

    The plotting backend is set to 'Agg' for non-interactive
    environments such as batch processing on compute clusters.

    Notes on the QA thresholds
    --------------------------
    The +/-2.5 pixel threshold is applied only to the difference
    between red and blue offsets.

    The 0 and +/-6.7 pixel reference positions are shown for
    comparison and do not affect the rejection fraction.
    """

    # Select a non-interactive backend for batch processing.
    matplotlib.use('Agg')

    # Create a 2x3 mosaic with five data panels and one colorbar panel.
    fig, axs = plt.subplot_mosaic(
        [
            [0, 1, 2],
            [3, 4, 'cbar'],
        ],
        figsize=(15, 8),
        layout='constrained',
    )

    # Choose the histogram resolution based on the sample size.
    if len(results) < 10:
        bins = max(1, len(results))
    elif len(results) < 50:
        bins = 10
    else:
        bins = 50

    # -------------------------------------------------------------
    # Panel 0: Distribution of relative red-blue offsets.
    # -------------------------------------------------------------
    _, bins_, _ = axs[0].hist(
        results['red_blue'],
        bins=bins,
        label='Red-Blue Offset',
    )

    # Mark the +/-2.5 pixel QA threshold.
    axs[0].axvline(
        -2.5, ls=':', alpha=.5, color='r',
        label='R-B Offset Threshold',
    )
    axs[0].axvline(2.5, ls=':', alpha=.5, color='r')
    axs[0].set_xlabel('Red offset - Blue offset')
    axs[0].legend()

    # -------------------------------------------------------------
    # Panel 1: Relative red-blue offset versus observing date.
    # -------------------------------------------------------------

    mjds = np.asarray(results['mjd'], dtype=int)

    norm = Normalize(
        vmin=np.min(mjds),
        vmax=np.max(mjds),
    )

    axs[1].scatter(
        np.asarray(results['mjd']).astype(int),
        results['red_blue'],
        c=np.asarray(results['mjd']).astype(int),
        cmap='viridis',
        norm=norm,
        marker='.',
        s=10,
    )

    # Add a legend entry for the offset measurements.
    axs[1].scatter(
        np.nan, np.nan,
        marker='.', color='k', s=10,
        label='Red-Blue Offset',
    )

    # Mark the relative-offset rejection thresholds.
    axs[1].axhline(
        -2.5, ls=':', alpha=.5, color='r',
        label='R-B Offset Threshold',
    )
    axs[1].axhline(2.5, ls=':', alpha=.5, color='r')
    axs[1].set_ylabel('Red offset - Blue offset')
    axs[1].set_xlabel('MJD')
    axs[1].legend()

    # -------------------------------------------------------------
    # Panel 2: Red offset versus blue offset, colored by MJD.
    # -------------------------------------------------------------
    im = axs[2].scatter(
        results['blue_offset'],
        results['red_offset'],
        c=np.asarray(results['mjd']).astype(int),
        cmap='viridis',
        norm=norm,
        marker='.',
        s=10,
    )

    # Identity line: red_offset == blue_offset.
    # Measurements on this line have zero relative red-blue offset.
    axs[2].axline(
        (0, 0), (1, 1),
        ls='--', alpha=.5, lw=.5, zorder=-1,
        color='k', label='No Offset',
    )

    # Lines parallel to the identity line indicate relative
    # red-blue offsets of +/-2.5 pixels.
    axs[2].axline(
        (0, 2.5), slope=1,
        ls='--', alpha=.5, lw=.5, zorder=-1,
        color='r', label='R-B Offset Threshold',
    )
    axs[2].axline(
        (0, -2.5), slope=1,
        ls='--', alpha=.5, lw=.5, zorder=-1,
        color='r',
    )

    # Mark reference trace positions along the blue-offset axis.
    for offset in (-6.7, 0, 6.7):
        axs[2].axvline(
            offset, ls=':', color='k', alpha=.5,
            label='Ref Trace Position' if offset == -6.7 else None,
        )

    # Mark the same reference positions along the red-offset axis.
    for offset in (-6.7, 0, 6.7):
        axs[2].axhline(
            offset, ls=':', color='k', alpha=.5,
        )

    axs[2].set_xlabel('Blue Offset')
    axs[2].set_ylabel('Red Offset')
    axs[2].legend()

    # Use equal scaling on both axes so that the identity line
    # and relative-offset thresholds have their expected geometry.
    axs[2].set_aspect('equal', adjustable='box')

    xlim = axs[2].get_xlim()
    ylim = axs[2].get_ylim()

    # Set identical red and blue offset limits.
    axs[2].set_xlim(
        min(xlim[0], ylim[0]),
        max(xlim[1], ylim[1]),
    )
    axs[2].set_ylim(
        min(xlim[0], ylim[0]),
        max(xlim[1], ylim[1]),
    )

    # -------------------------------------------------------------
    # Panels 3 and 4: Individual camera offset distributions.
    # -------------------------------------------------------------


    if len(results) == 0:
        # Default histogram range when no measurements are available.
        bins_ = np.linspace(-10, 10, 21)

    else:
        # Start with histogram edges derived from the blue offsets.
        bins_ = np.histogram_bin_edges(
            results['blue_offset'],
            bins=bins,
        )

        width = bins_[1] - bins_[0]

        # Extend the histogram edges so that both the red and blue
        # offset distributions fit within the same binning scheme.
        nleft = max(
            0,
            int(np.ceil(
                (bins_[0] - np.nanmin(results['red_offset'])) / width
            )),
        )

        nright = max(
            0,
            int(np.ceil(
                (np.nanmax(results['red_offset']) - bins_[-1]) / width
            )),
        )

        # Construct the shared histogram bin edges.
        bins_ = bins_[0] + np.arange(
            -nleft, len(bins_) + nright
        ) * width


    # Plot blue and red offsets using identical histogram bins.
    for a, color, c in [(3, 'Blue', 'C9'), (4, 'Red', 'C1')]:
        axs[a].hist(
            results[f'{color.lower()}_offset'],
            bins=bins_,
            label='Offset',
            color=c,
        )

        # Ensure that the displayed range extends at least
        # from -10 to +10 pixels.
        xmin, xmax = axs[a].get_xlim()
        axs[a].set_xlim(
            min(xmin, -10),
            max(xmax, 10),
        )

        # Show the reference trace positions.
        axs[a].axvline(
            -6.7, ls=':', color='k',
            label='Ref Trace Position', alpha=.5,
        )
        axs[a].axvline(
            6.7, ls=':', color='k', alpha=.5,
        )
        axs[a].axvline(
            0, ls=':', color='k', alpha=.5,
        )

        axs[a].set_xlabel(
            f'{color} offset (Mean of Arc Trace Pos - Flat Trace Pos)'
        )
        axs[a].legend()

    # -------------------------------------------------------------
    # Shared colorbar indicating the observing MJD.
    # -------------------------------------------------------------
    axs['cbar'].axis('off')

    # Place a horizontal colorbar inside the otherwise empty panel.
    cax_inset = inset_axes(
        axs['cbar'],
        width='90%',
        height='10%',
        loc='center',
        borderpad=0,
    )

    fig.colorbar(
        im,
        cax=cax_inset,
        shrink=0.7,
        orientation='horizontal',
        pad=0.1,
        label='MJD',
    )

    # -------------------------------------------------------------
    # Calculate the percentage of measurements failing the
    # relative red-blue trace-offset threshold.
    # -------------------------------------------------------------
    offsets_rb = np.array(results['red_blue']).astype(float)

    if len(offsets_rb) == 0:
        perc = '-'
    else:
        perc = (
            f'{(len(offsets_rb[np.abs(offsets_rb) > 2.5]) / len(offsets_rb) * 100):.2f}'
        )

    # Pass the observatory explicitly or derive it from filename.
    fig.suptitle(
        f"{obs.upper()}: {perc}% Rejected"
    )

    # Save the QA figure and release its resources.
    fig.savefig(filename)
    plt.close(fig)
