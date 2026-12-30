"""Keep display controls usable while a private scientific job is running."""
import copy
from PyQt6 import QtCore, QtWidgets

# These actions alter data/parameters or launch another numerical job, even
# though their buttons happen to live alongside a plot.
_LOCKED_BUTTONS = {
    'adopt_best_RV__o_c_GLS_per',
    'adopt_mpl_param',
    'calc_MLP',
    'calc_TLS',
    'calc_TLS_o_c',
    'adopt_tls_o_c_param',
    'remove_mcmc_samples',
    'remove_ns_samples',
}
_DISPLAY_FIELDS = (
    'nbody_plot_options',
    'ast_colors',
    'gls_colors',
    'rvs_colors',
    'tra_colors',
    'ttv_colors',
    'act_colors',
    'activity_jitter_color',
    'mcmc_corner_plot_file',
    'nest_corner_plot_file',
    'planet_radius_stellar_source',
    'pyqt_color_alpha_act',
    'pyqt_symbols_act',
    'pyqt_symbols_size_act',
    'pyqt_color_alpha_rvs',
    'pyqt_color_alpha_tra',
    'pyqt_symbols_ast',
    'pyqt_symbols_rvs',
    'pyqt_symbols_tra',
    'pyqt_symbols_ttv',
    'pyqt_symbols_size_ast',
    'pyqt_symbols_size_rvs',
    'pyqt_symbols_size_tra',
    'pyqt_symbols_size_ttv',
)


class ControlLock(QtCore.QObject):
    """Keep individual scientific editors locked through intermediate updates."""

    def __init__(self, controls):
        super().__init__()
        self.controls = {control for control in controls
                         if isinstance(control, QtWidgets.QWidget)}
        self.active = True
        for control in self.controls:
            control.installEventFilter(self)

    def eventFilter(self, control, event):
        if self.active and event.type() == QtCore.QEvent.Type.EnabledChange:
            if control.isEnabledTo(control.parentWidget()):
                control.setEnabled(False)
        return False

    def release(self):
        """Remove guards before restoring each editor's original enabled state."""
        self.active = False
        for control in self.controls:
            control.removeEventFilter(self)
        self.controls.clear()


def lockable_controls(gui, controls):
    """Exclude presentation controls; leave their existing enabled state intact."""
    roots = [getattr(gui, name, None) for name in (
        'plot_tabs', 'plot_options_tabs', 'tabWidget_7', 'rv_phase_options',
        'N_body_tab', 'dialog_select_param_cornerplot',
        'tab_22', 'tab_31')]
    transit_phase = getattr(gui, 'transit_phase_view', None)
    roots.append(getattr(transit_phase, 'dialog', None))
    roots = [root for root in roots if isinstance(root, QtWidgets.QWidget)]
    locked = []
    for control in controls:
        # Tab-bar scroll buttons navigate pages without changing the model.
        if (isinstance(control, QtWidgets.QWidget)
                and isinstance(control.parentWidget(), QtWidgets.QTabBar)):
            continue
        if 'readme' in getattr(control, 'objectName', lambda: '')().lower():
            continue
        if getattr(control, 'objectName', lambda: '')() in (
                'button_orb_evol', 'run_orb_evol_arbitary', 'More_info'):
            continue
        if isinstance(control, QtWidgets.QWidget):
            in_plot = any((root is control or root.isAncestorOf(control) for root in roots))
            if in_plot and control.objectName() not in _LOCKED_BUTTONS:
                # Include editors inside a display spin box/combo box and
                # menus belonging to the independent Notes editor as well.
                locked_parent = control.parentWidget()
                if locked_parent is None or locked_parent.objectName() not in _LOCKED_BUTTONS:
                    continue
        if isinstance(control, QtWidgets.QMenuBar):
            # Keep menus usable while the worker fits its private snapshot.
            locked.extend(action.menu() for action in control.actions()
                          if action.menu() is not None
                          and action.menu().objectName() not in (
                              'menuRVmod', 'menuEdit', 'menuview', 'menuHelp', 'menuSettings'))
            continue
        locked.append(control)
    # Lock editors individually. Their panels, labels and nested tab bars
    # remain enabled for inspection; ControlLock guards later synchronization.
    return locked


def preserve_sampler_display_settings(previous, fitted):
    """Keep plot preferences without replacing a new chain's column identities."""
    previous_settings = getattr(previous, 'lbf', None)
    fitted_settings = getattr(fitted, 'lbf', None)
    if not isinstance(previous_settings, dict) or not isinstance(fitted_settings, dict):
        return

    previous_labels = list(previous_settings.get('OrigLabels', []))
    fitted_labels = list(fitted_settings.get('OrigLabels', []))
    if not fitted_labels:
        return

    # Global appearance settings do not describe the sampled parameter order.
    for key, value in previous_settings.items():
        if isinstance(key, str) and key != 'OrigLabels':
            fitted_settings[key] = copy.deepcopy(value)

    # Match by identity even when a parameter was added, removed, or reordered.
    # Ambiguous labels retain the new run's defaults.
    for column, label in enumerate(fitted_labels):
        if previous_labels.count(label) != 1 or fitted_labels.count(label) != 1:
            continue
        previous_column = previous_labels.index(label)
        if previous_column in previous_settings:
            fitted_settings[column] = copy.deepcopy(previous_settings[previous_column])


def preserve_display_settings(source, result):
    """Adopting fitted parameters must not revert colors edited during the job."""
    for name in _DISPLAY_FIELDS:
        if hasattr(source, name):
            setattr(result, name, copy.deepcopy(getattr(source, name)))
    for name in ('mcmc_sampler', 'ns_sampler'):
        previous_sampler = getattr(source, name, None)
        fitted_sampler = getattr(result, name, None)
        preserve_sampler_display_settings(previous_sampler, fitted_sampler)
    # Simulations run independently of inference. Keep their inputs and cached
    # results when adopting a fit that started before the simulation finished.
    for name in vars(source):
        if (name.startswith(('evol_', 'nbody_', 'rebound_'))
                or name.endswith('_arb')
                or name in ('swift_evol', 'phase_period_source', 'pl_arb_test',
                            'pl_arb_use', 'arb_st_mass', 'GR_step')):
            setattr(result, name, copy.deepcopy(getattr(source, name)))


def adopt_orbital_results(source, result):
    """Publish integration histories without replacing fitted parameters."""
    for name in vars(result):
        if (name.startswith(('evol_', 'rebound_'))
                or name in ('swift_evol', 'phase_period_source', 'pl_arb_test')):
            setattr(source, name, getattr(result, name))
