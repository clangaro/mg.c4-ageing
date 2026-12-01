"""Age parsing from Tabula Muris Senis donor IDs and Census stages."""

import pytest

from mgc4_ageing.ages import parse_age_months


def test_parse_age_months():
    assert parse_age_months("24_58_M", "20-month-old stage and over") == 24.0
    assert parse_age_months("3_56_F", "3-month-old stage") == 3.0


@pytest.mark.parametrize(
    ("donor_id", "stage"),
    [
        ("18_45_M", "3-month-old stage"),
        ("m3", "3-month-old stage"),
        ("3_8_M", "3 month-old stage"),
    ],
)
def test_parse_age_months_rejects(donor_id: str, stage: str):
    with pytest.raises(ValueError):
        parse_age_months(donor_id, stage)
