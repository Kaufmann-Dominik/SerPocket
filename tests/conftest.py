from pathlib import Path

import pytest

from protease_pockets.config import Settings

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests" / "fixtures"


@pytest.fixture(scope="session")
def settings() -> Settings:
    return Settings(ROOT / "config")


@pytest.fixture(scope="session")
def fixtures() -> Path:
    return FIXTURES
