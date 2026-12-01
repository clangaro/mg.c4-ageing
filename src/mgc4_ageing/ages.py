"""Ages of Tabula Muris Senis mice."""

import re

import pandas as pd


def parse_age_months(donor_id: str, stage: str) -> float:
    """Return the age in months encoded in a Tabula Muris Senis donor ID.

    The age is the leading number of the donor ID ("24_58_M" is 24 months) and must
    agree with the Census development stage.

    Raises
    ------
    ValueError
        If either value cannot be parsed or the two disagree.
    """
    donor_match = re.match(r"(\d+)_", str(donor_id))
    # Census gives the oldest mice the open-ended stage "20-month-old stage and over".
    stage_match = re.fullmatch(r"(\d+)-month-old stage( and over)?", str(stage))
    if not donor_match or not stage_match:
        raise ValueError(f"cannot parse age from donor_id={donor_id!r}, stage={stage!r}")
    age, stage_age = float(donor_match.group(1)), float(stage_match.group(1))
    open_ended = stage_match.group(2) is not None
    if (age < stage_age) if open_ended else (age != stage_age):
        raise ValueError(f"donor_id={donor_id!r} disagrees with stage={stage!r}")
    return age


def add_age(obs: pd.DataFrame) -> pd.DataFrame:
    """Add an age_months column parsed from donor_id and development_stage."""
    pairs = obs[["donor_id", "development_stage"]].astype(str).drop_duplicates()
    age_of = {
        (donor, stage): parse_age_months(donor, stage)
        for donor, stage in pairs.itertuples(index=False)
    }
    obs["age_months"] = [
        age_of[(str(donor), str(stage))]
        for donor, stage in zip(obs["donor_id"], obs["development_stage"], strict=True)
    ]
    return obs
