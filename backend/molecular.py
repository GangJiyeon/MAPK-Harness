"""Saved molecular benchmark; no live chemistry or MAPK parameter conversion."""
import json
from pathlib import Path


def sotorasib_case():
    return json.loads((Path(__file__).parent / 'data' / 'sotorasib.json').read_text())


def g12d_contact_case():
    return json.loads((Path(__file__).parent / 'data' / 'g12d-contact.json').read_text())
