"""Synchronize existing Designer GP link controls with session fit choices."""


LINK_PARAMETERS = (
    ('RotKernel', (('rot_kernel_time_sc', 1), ('rot_kernel_Per', 2),
                   ('rot_kernel_fact', 3))),
    ('SHOKernel', (('sho_kernel_Q', 1), ('sho_kernel_omega', 2))),
    ('dSHOKernel', (('double_sho_kernel_P', 1), ('double_sho_kernel_Q0', 2),
                    ('double_sho_kernel_dQ', 3))),
)


def update_links(view, session):
    """Temporarily disable linked RV parameters and restore independent choices."""
    # Keep these choices on the session so copying/switching sessions cannot
    # restore another session's Fit flags when a link is released.
    independent_flags = session.__dict__.setdefault('_gp_unlinked_fit_flags', {})
    selections = session.__dict__.setdefault('_gp_link_selections', {})
    links = [False] * 6

    for kernel, parameters in LINK_PARAMETERS:
        matching = session.gp_kernel == kernel and session.tra_gp_kernel == kernel
        for suffix, index in parameters:
            fit_control = getattr(view, 'use_GP_' + suffix)
            value_control = getattr(view, 'GP_' + suffix)
            link_control = getattr(view, 'use_tra_GP_' + suffix + '_link_to_RV')
            key = (kernel, index)
            selections[key] = link_control.isChecked()
            linked = matching and selections[key]

            if linked:
                if key not in independent_flags:
                    independent_flags[key] = fit_control.isChecked()
                fit_control.setChecked(False)
                links[index] = True
            elif key in independent_flags:
                fit_control.setChecked(independent_flags.pop(key))

            fit_control.setEnabled(not linked)
            value_control.setEnabled(not linked)

    session.link_RV_GP = links


def restore_links(view, session):
    """Restore link selections before applying another session's enabled state."""
    selections = getattr(session, '_gp_link_selections', None)
    if selections is None:
        # Older sessions saved only the effective links of the active kernel.
        links = session.link_RV_GP
        selections = {}
        for kernel, parameters in LINK_PARAMETERS:
            for suffix, index in parameters:
                selections[kernel, index] = (kernel == session.tra_gp_kernel
                                              and index < len(links) and bool(links[index]))
        session._gp_link_selections = selections

    for kernel, parameters in LINK_PARAMETERS:
        for suffix, index in parameters:
            control = getattr(view, 'use_tra_GP_' + suffix + '_link_to_RV')
            control.setChecked(bool(selections.get((kernel, index), False)))
    update_links(view, session)
