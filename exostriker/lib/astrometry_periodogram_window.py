"""Independent, read-only periodogram window for absolute epoch astrometry."""
import copy

import numpy as np
from PyQt6 import QtCore, QtWidgets
import pyqtgraph as pg

from astrometry_periodogram import frequency_grid, scan_periodogram, session_series


class PeriodogramWorker(QtCore.QThread):
    """Evaluate a private snapshot without blocking the plotting window."""

    progress_changed = QtCore.pyqtSignal(int)
    result_ready = QtCore.pyqtSignal(object)
    failed = QtCore.pyqtSignal(str)

    def __init__(self, snapshot, settings, parent=None):
        super().__init__(parent)
        self.snapshot = snapshot
        self.settings = settings

    def run(self):
        try:
            if self.isInterruptionRequested():
                raise InterruptedError('Astrometric periodogram cancelled.')
            series = session_series(
                self.snapshot, self.settings['source'],
                self.settings['mission'], self.settings['baseline'],
            )
            frequencies = frequency_grid(
                series.times, self.settings['minimum_period'],
                self.settings['maximum_period'], self.settings['oversampling'],
            )
            result = scan_periodogram(
                series, frequencies, progress=self.progress_changed.emit,
                cancelled=self.isInterruptionRequested,
            )
            result['settings'] = self.settings.copy()
            result['session_name'] = str(self.snapshot.name)
            if not self.isInterruptionRequested():
                self.result_ready.emit(result)
        except InterruptedError:
            self.failed.emit('Astrometric periodogram cancelled.')
        except Exception as error:
            self.failed.emit(f'{type(error).__name__}: {error}')


class AstrometryPeriodogramWindow(QtWidgets.QDialog):
    """Keep search settings, plots, and worker results outside the fit session."""

    def __init__(self, gui, session):
        super().__init__(gui)
        from astrometry_periodogram_ui import Ui_AstrometryPeriodogram

        self.ui = Ui_AstrometryPeriodogram()
        self.ui.setupUi(self)
        self.session = session
        self.worker = None
        self.result = None
        self.closing = False
        self.readme_dialog = None
        self.ui.maximum_period.setValue(gui.gls_max_period.value())
        self.ui.oversampling.setValue(gui.gls_ofac.value())
        self.input_controls = (
            self.ui.catalogue_source, self.ui.model_source,
            self.ui.mission, self.ui.baseline,
            self.ui.minimum_period, self.ui.maximum_period, self.ui.oversampling,
        )
        for control in self.input_controls:
            if isinstance(control, QtWidgets.QRadioButton):
                signal = control.toggled
            elif isinstance(control, QtWidgets.QComboBox):
                signal = control.currentIndexChanged
            else:
                signal = control.valueChanged
            signal.connect(self.invalidate)
        for control in (
            self.ui.combined_search, self.ui.ra_search, self.ui.dec_search,
            self.ui.all_searches,
            self.ui.show_fap, self.ui.show_window, self.ui.log_period,
        ):
            control.toggled.connect(self.draw)
        self.ui.normalization.currentIndexChanged.connect(self.draw)
        self.ui.run.clicked.connect(self.start)
        self.ui.cancel.clicked.connect(self.cancel)
        self.ui.close.clicked.connect(self.close)
        self.ui.export.clicked.connect(self.export)
        self.ui.readme.clicked.connect(self.show_readme)

        self.ui.power_plot.addLegend()
        self.ui.power_plot.setLabel('bottom', 'Period', units='days')
        self.ui.power_plot.setLabel('left', 'Δ ln L')
        self.ui.window_plot.setLabel('bottom', 'Period', units='days')
        self.ui.window_plot.setLabel('left', 'Sampling window')
        self.ui.window_plot.setYRange(0., 1.)
        for plot in (self.ui.power_plot, self.ui.window_plot):
            plot.showGrid(x=False, y=False)
            for side in ('top', 'right'):
                plot.showAxis(side)
                axis = plot.getAxis(side)
                axis.setStyle(showValues=False)
                axis.setTicks([])
            plot.setLogMode(x=self.ui.log_period.isChecked(), y=False)
        self.draw()

    def show_readme(self):
        """Show Designer-authored method explanations and original paper links."""
        if self.readme_dialog is None:
            from astrometry_periodogram_readme_ui import Ui_AstrometryPeriodogramReadme

            self.readme_dialog = QtWidgets.QDialog(self)
            self.readme_ui = Ui_AstrometryPeriodogramReadme()
            self.readme_ui.setupUi(self.readme_dialog)
        self.readme_dialog.show()
        self.readme_dialog.raise_()
        self.readme_dialog.activateWindow()

    def invalidate(self, *args):
        """Do not leave a spectrum labelled with settings it was not computed for."""
        self.result = None
        self.ui.export.setEnabled(False)
        self.ui.power_plot.clear()
        self.ui.window_plot.clear()
        self.ui.result_info.setText('Settings changed. Press Run to calculate a new periodogram.')

    def settings(self):
        return dict(
            source='model' if self.ui.model_source.isChecked() else 'catalogue',
            mission=('both', 'gaia', 'hipp')[self.ui.mission.currentIndex()],
            baseline=('five', 'motion', 'position', 'fixed')[self.ui.baseline.currentIndex()],
            minimum_period=self.ui.minimum_period.value(),
            maximum_period=self.ui.maximum_period.value(),
            oversampling=self.ui.oversampling.value(),
        )

    def start(self):
        """Snapshot current session values; all extraction and fitting is private."""
        if self.worker is not None:
            return
        self.closing = False
        self.invalidate()
        try:
            snapshot = copy.deepcopy(self.session())
        except Exception as error:
            self.ui.result_info.setText(f'Cannot copy the current session: {error}')
            return
        self.ui.progress.setValue(0)
        self.ui.result_info.setText('Preparing selected astrometry and evaluating trial frequencies…')
        for control in self.input_controls:
            control.setEnabled(False)
        self.ui.run.setEnabled(False)
        self.ui.cancel.setEnabled(True)
        self.worker = PeriodogramWorker(snapshot, self.settings(), self)
        self.worker.progress_changed.connect(self.ui.progress.setValue)
        self.worker.result_ready.connect(self.publish)
        self.worker.failed.connect(self.ui.result_info.setText)
        self.worker.finished.connect(self.worker_finished)
        self.worker.start()

    def cancel(self):
        if self.worker is not None:
            self.worker.requestInterruption()
            self.ui.result_info.setText('Cancelling…')

    def worker_finished(self):
        """Release the worker only after its thread has stopped."""
        self.worker.deleteLater()
        self.worker = None
        for control in self.input_controls:
            control.setEnabled(True)
        self.ui.run.setEnabled(True)
        self.ui.cancel.setEnabled(False)
        if self.closing:
            self.close()

    def publish(self, result):
        self.result = result
        self.ui.export.setEnabled(True)
        self.ui.progress.setValue(100)
        self.draw()

    def selected_search(self):
        """Return the primary search; Combined anchors the All three view."""
        if self.ui.ra_search.isChecked():
            return 'ra', 'RA-only projected search', '#e59936', 'ra_rank', 2
        if self.ui.dec_search.isChecked():
            return 'dec', 'Dec-only projected search', '#64b964', 'dec_rank', 2
        return 'joint', 'Combined RA + Dec', '#4b9fea', 'orbit_rank', 4

    def draw(self, *args):
        """Change display normalization without recomputing or touching the fit."""
        self.ui.window_plot.setVisible(self.ui.show_window.isChecked())
        for plot in (self.ui.power_plot, self.ui.window_plot):
            plot.setLogMode(x=self.ui.log_period.isChecked(), y=False)
        if self.result is None:
            return
        result = self.result
        self.ui.power_plot.clear()
        self.ui.window_plot.clear()
        normalized = self.ui.normalization.currentIndex() == 1
        scale = 1.
        if normalized:
            scale = 2. / result['chi2_null'] if result['chi2_null'] > 0. else 0.
        label = 'Δ χ² / χ² baseline' if normalized else 'Δ ln L'
        self.ui.power_plot.setLabel('left', label)
        order = np.argsort(result['periods'])
        periods = result['periods'][order]
        key, name, color, rank_key, maximum_rank = self.selected_search()
        traces = [(key, name, color)]
        if self.ui.all_searches.isChecked():
            traces.extend((('ra', 'RA-only projected search', '#e59936'),
                           ('dec', 'Dec-only projected search', '#64b964')))
        for trace_key, trace_name, trace_color in traces:
            self.ui.power_plot.plot(
                periods, result[trace_key][order] * scale,
                pen=pg.mkPen(trace_color, width=1.5), name=trace_name,
            )
        fap = result['fap'][key]
        if self.ui.show_fap.isChecked() and fap is not None:
            threshold_scale = 1. if normalized else result['chi2_null'] / 2.
            fap_label_prefix = 'Combined ' if self.ui.all_searches.isChecked() else ''
            for level, threshold in fap['thresholds'].items():
                self.ui.power_plot.addItem(pg.InfiniteLine(
                    threshold * threshold_scale, angle=0,
                    pen=pg.mkPen('#888888', style=QtCore.Qt.PenStyle.DotLine),
                    label=f'{fap_label_prefix}FAP ≤ {100. * level:g}%',
                ))
        self.ui.window_plot.plot(periods, result['window'][order], pen=pg.mkPen('#999999'))
        best = int(np.argmax(result[key]))
        best_period = result['periods'][best]
        marker_position = np.log10(best_period) if self.ui.log_period.isChecked() else best_period
        self.ui.power_plot.addItem(pg.InfiniteLine(
            marker_position, angle=90,
            pen=pg.mkPen('#bb6666', style=QtCore.Qt.PenStyle.DashLine),
        ))
        for plot in (self.ui.power_plot, self.ui.window_plot):
            plot.enableAutoRange()
        settings = result['settings']
        source = 'Catalogue single-star residuals' if settings['source'] == 'catalogue' else 'Current model O−C'
        info = (
            f"Session snapshot: {result['session_name']}. {source}; "
            f"{result['count']} scans; span {result['span']:.6g} days; "
            f"{len(periods):,} frequencies; baseline rank {result['baseline_rank']}.\n"
            f"{name}. Best grid period: {best_period:.9g} days; Δ ln L = {result[key][best]:.8g}; "
            f"baseline ln L = {result['null_lnlike']:.8g}; "
            f"trial rank {result[rank_key][best]}/{maximum_rank}.\n"
            + '; '.join(result['labels'])
        )
        if fap is None:
            info += '\nGrid FAP unavailable: zero baseline power or no measurable trial motion.'
        else:
            bound = fap['peak_upper_bound']
            bound_text = '< 1e-300' if bound < 1e-300 else f'≤ {bound:.6g}'
            info += f'\nGrid FAP upper bound {bound_text} (normalized GLS; fixed model, Gaussian errors).'
        if self.ui.all_searches.isChecked():
            for trace_key, trace_name in (('ra', 'RA'), ('dec', 'Dec')):
                trace_fap = result['fap'][trace_key]
                if trace_fap is None:
                    info += f' {trace_name} FAP unavailable.'
                else:
                    bound = trace_fap['peak_upper_bound']
                    bound_text = '< 1e-300' if bound < 1e-300 else f'≤ {bound:.6g}'
                    info += f' {trace_name} FAP {bound_text}.'
        self.ui.result_info.setText(info)

    def export(self):
        """Export raw likelihood improvements and the settings used for this run."""
        if self.result is None:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, 'Export astrometric periodogram', 'astrometric_periodogram.csv', 'CSV (*.csv)',
        )
        if not path:
            return
        result = self.result
        columns = np.column_stack([
            result[key] for key in ('periods', 'frequencies', 'joint', 'ra', 'dec', 'window', 'orbit_rank')
        ])
        displayed_search = 'all' if self.ui.all_searches.isChecked() else self.selected_search()[0]
        header = (
            f"Session snapshot: {result['session_name']}\n"
            + str(result['settings']) + '\n' + '; '.join(result['labels'])
            + f"\nchi2_null={result['chi2_null']:.16g}, "
            f"null_lnlike={result['null_lnlike']:.16g}, baseline_rank={result['baseline_rank']}"
            + f"\ndisplayed_search={displayed_search}"
            + f"\nNormalized GLS grid FAP upper bounds: {result['fap']}"
            + '\nperiod_days,frequency_per_day,joint_delta_lnL,ra_only_delta_lnL,'
            'dec_only_delta_lnL,temporal_window,orbit_rank'
        )
        try:
            np.savetxt(path, columns, delimiter=',', header=header)
        except OSError as error:
            QtWidgets.QMessageBox.warning(self, 'Export failed', str(error))

    def closeEvent(self, event):
        """Cancel safely before releasing a window with an active thread."""
        if self.worker is not None:
            self.closing = True
            self.cancel()
            if self.property('exostriker_shutdown'):
                self.worker.wait()
            else:
                event.ignore()
                return
        super().closeEvent(event)

    def reject(self):
        """Route Escape through the same cancellation path as the close button."""
        if self.worker is not None:
            self.closing = True
            self.cancel()
            return
        super().reject()
