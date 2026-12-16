"""Fast calculation snapshots, retaining dill support for custom session objects."""
import pickle
import io
import dill


class _SessionPickler(pickle.Pickler):
    def reducer_override(self, obj):
        if getattr(obj, '__module__', None) == '__main__':
            raise pickle.PicklingError('Interactive definitions require dill')
        return NotImplemented


def _pickle_dump(value, stream):
    _SessionPickler(stream, protocol=pickle.HIGHEST_PROTOCOL).dump(value)


def dumps(value):
    try:
        stream = io.BytesIO()
        _pickle_dump(value, stream)
        return stream.getvalue()
    except Exception:
        stream.close()
        return dill.dumps(value, protocol=pickle.HIGHEST_PROTOCOL)


def dump(value, stream):
    start = stream.tell()
    try:
        _pickle_dump(value, stream)
    except Exception:
        stream.seek(start)
        stream.truncate()
        dill.dump(value, stream, protocol=pickle.HIGHEST_PROTOCOL)


def _restore_filehandle(name, mode, position, closed, *options):
    """Keep serialized descriptor numbers from closing unrelated live files."""
    if isinstance(name, int) and closed:
        # Missing session paths can become closed TemporaryFiles during a dill
        # load. Their numeric names belong to the old process, not this one.
        name = '<fdopen>'
    return dill._dill._create_filehandle(name, mode, position, closed, *options)


class _SessionUnpickler(dill.Unpickler):
    def find_class(self, module, name):
        if module in ('dill._dill', 'dill.dill') and name == '_create_filehandle':
            return _restore_filehandle
        return super().find_class(module, name)


def load(stream):
    """Restore a session without reusing closed files' descriptor numbers."""
    return _SessionUnpickler(stream).load()


def loads(data):
    """Restore a session snapshot from bytes."""
    return load(io.BytesIO(data))
