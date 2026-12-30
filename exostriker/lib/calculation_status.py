"""Keep the active calculation visible in the existing Designer status bar."""
from PyQt6 import QtCore, QtWidgets


class CalculationStatus(QtCore.QObject):
    """Protect a running job's message from status tips and unrelated redraws."""

    def __init__(self, window, message):
        super().__init__(window)
        self.window = window
        self.bar = window.statusBar()
        self.message = message
        self.active = True
        self.restoring = False
        window.installEventFilter(self)
        self.bar.messageChanged.connect(self.restore_message)
        self.bar.showMessage(message)

    def eventFilter(self, watched, event):
        # QMainWindow consumes even an empty status tip by clearing its bar.
        if self.active and event.type() == QtCore.QEvent.Type.StatusTip:
            return True
        return False

    def restore_message(self, message):
        if not self.active or self.restoring or message == self.message:
            return
        self.restoring = True
        try:
            self.bar.showMessage(self.message)
        finally:
            self.restoring = False

    def update(self, message):
        """Publish an intentional progress/stopping update for this job."""
        self.message = message
        self.bar.showMessage(message)

    def release(self):
        """Restore ordinary status tips and messages when the job ends."""
        if not self.active:
            return
        self.active = False
        self.window.removeEventFilter(self)
        self.bar.messageChanged.disconnect(self.restore_message)
        self.deleteLater()


def begin_status(window, operation, options):
    """Protect the prepared run description, with a fallback for every job."""
    if not isinstance(window, QtWidgets.QMainWindow):
        return None
    labels = {
        'optimize': 'Fitting model',
        'native_joint': 'Fitting joint model with native Fortran',
        'scipy': 'Fitting model with SciPy',
        'nested': 'Nested sampling in progress',
        'mcmc': 'MCMC in progress',
        'corner': 'Generating corner plot',
        'mlp': 'Calculating likelihood periodogram',
        'tls': 'Searching for transit events',
    }
    fallback = labels.get(operation, 'Calculation in progress')
    if operation in ('optimize', 'native_joint', 'scipy') and options.get('ff') == 0:
        fallback = 'Evaluating current model'
    message = window.statusBar().currentMessage() or fallback
    return CalculationStatus(window, message)


def update_status(window, message):
    """Update a protected job, or use ordinary status messages when idle."""
    status = getattr(window, '_calculation_status', None)
    if isinstance(status, CalculationStatus):
        status.update(message)
    else:
        window.statusBar().showMessage(message)
