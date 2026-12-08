import pytest

import iDiffIR


@pytest.mark.unit
def test_version_present() -> None:
    assert hasattr(iDiffIR, "__version__")
