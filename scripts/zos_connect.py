"""OpticStudio standalone connection. Edit ZOS_INSTALL for custom installs."""
from contextlib import contextmanager
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

@contextmanager
def connect(path):
    import clr
    install = Path(os.environ.get('ZOS_INSTALL', r'C:\Program Files\Ansys Zemax OpticStudio 2024 R1.03'))
    clr.AddReference(str(install/'ZOSAPI_NetHelper.dll'))
    import ZOSAPI_NetHelper
    if not ZOSAPI_NetHelper.ZOSAPI_Initializer.Initialize(str(install)):
        raise RuntimeError(f'OpticStudio initialization failed: {install}')
    clr.AddReference(str(install/'ZOSAPI_Interfaces.dll'))
    clr.AddReference(str(install/'ZOSAPI.dll'))
    import ZOSAPI
    app = ZOSAPI.ZOSAPI_Connection().CreateNewApplication()
    if app is None:
        raise RuntimeError('Could not start OpticStudio standalone')
    try:
        if not app.IsValidLicenseForAPI or app.PrimarySystem is None:
            raise RuntimeError(f'Licensed primary system unavailable ({app.LicenseStatus})')
        system = app.PrimarySystem
        if not system.LoadFile(str(Path(path).resolve()), False):
            raise RuntimeError(f'Could not load {path}')
        yield system, ZOSAPI
    finally:
        app.CloseApplication()

