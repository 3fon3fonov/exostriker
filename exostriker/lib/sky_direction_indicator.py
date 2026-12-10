"""Fixed screen annotations for relative astrometry sky plots."""


def update_sky_directions(panel, enabled):
    """Show north/east directions without changing the plot's data limits."""
    import pyqtgraph as pg

    view = panel.getViewBox()
    label = getattr(view, '_sky_direction_label', None)
    if label is None:
        label = pg.LabelItem(parent=view, size='11pt', bold=True)
        label.anchor(itemPos=(1, 0), parentPos=(1, 0), offset=(-12, 12))
        label.setZValue(1000)
        view._sky_direction_label = label

    east = '←' if view.state['xInverted'] else '→'
    north = '↓' if view.state['yInverted'] else '↑'
    label.setText('N ' + north + '&nbsp;&nbsp; E ' + east)
    label.setVisible(bool(enabled))
