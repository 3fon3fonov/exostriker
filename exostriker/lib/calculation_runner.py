"""Private subprocess entry point; deliberately avoids importing the GUI."""
import os
import json
from pathlib import Path
import sys
import traceback


def main():
    # Also works from a source checkout; only the installed package's own paths
    # are used when invoked by an installed ProcessWorker.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    import job_serialization
    from calculation_job import calculate
    if sys.argv[1] == '--warm':
        folder = Path(sys.argv[2])
        import RV_mod  # Import once, before the user submits a session.
        (folder / 'ready').touch()
        command = sys.stdin.buffer.readline()
        if not command:
            return
        command = json.loads(command)
        os.chdir(command['cwd'])
        os.environ['EXOSTRIKER_MASTER_DEADLINE'] = str(command.get('master_deadline', 0.0))
        request, response = folder / 'request.dill', folder / 'response.dill'
    else:
        request, response = map(Path, sys.argv[1:])
    os.environ['EXOSTRIKER_STAGE_DEADLINE_PATH'] = str(request.parent / 'stage_deadline.json')
    try:
        with request.open('rb') as stream:
            fit, operation, options = job_serialization.load(stream)
        fitted = calculate(fit, operation, options)
        if operation in ('optimize', 'native_joint', 'scipy', 'mcmc', 'nested'):
            if not getattr(fitted, 'bound_error', False):
                from astrometry_plot_results import prepare_results
                prepare_results(fitted)
        result = ('result', fitted)
    except BaseException as exc:
        # Keep technical details in Stdout/Stderr, while the GUI dialog shows
        # only the actionable problem rather than internal paths and frames.
        traceback.print_exc()
        message = str(exc).strip()
        if isinstance(exc, KeyError):
            message = f'Missing entry {message}. See Stdout/Stderr for the full traceback.'
        result = ('error', f'{type(exc).__name__}: {message}' if message else type(exc).__name__)
    temporary = response.with_suffix('.tmp')
    with temporary.open('wb') as stream:
        job_serialization.dump(result, stream)
    os.replace(temporary, response)
    # Keep ownership of any sampling/native descendants until the supervisor has
    # collected the result and cleaned up the entire process tree.
    sys.stdin.buffer.read(1)


if __name__ == '__main__':
    main()
