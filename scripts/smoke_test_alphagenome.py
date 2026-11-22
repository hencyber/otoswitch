#!/usr/bin/env python3
"""Röktest: svarar AlphaGenome-API:t, och vilken version/vilka metoder finns?

Detta skript antar INGENTING om API:ets form. Det installerade paketets
faktiska yta skrivs ut, så att resten av koden kan byggas mot det som
verkligen finns - inte mot det en rapport påstår finns.

    python scripts/smoke_test_alphagenome.py
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

from dotenv import load_dotenv

load_dotenv(Path(__file__).resolve().parents[1] / ".env")


def main() -> int:
    try:
        import alphagenome
    except ImportError:
        print("alphagenome är inte installerat. Kör: uv pip install -e .")
        return 1

    print(f"alphagenome version: {getattr(alphagenome, '__version__', 'okänd')}")

    import importlib
    import pkgutil

    print("\nModuler i paketet:")
    for mod in pkgutil.walk_packages(alphagenome.__path__, "alphagenome."):
        print(f"  {mod.name}")

    # Hitta en klientfabrik utan att gissa sökvägen.
    client_module = None
    for candidate in ("alphagenome.models.v2.dna_client", "alphagenome.models.dna_client"):
        try:
            client_module = importlib.import_module(candidate)
            print(f"\nKlientmodul hittad: {candidate}")
            break
        except ImportError:
            continue

    if client_module is None:
        print("\nIngen känd klientmodul hittades - inspektera listan ovan manuellt.")
        return 1

    print("Publika namn i klientmodulen:")
    for name in sorted(n for n in dir(client_module) if not n.startswith("_")):
        print(f"  {name}")

    api_key = os.environ.get("ALPHA_GENOME_API_KEY")
    if not api_key:
        print("\nALPHA_GENOME_API_KEY saknas i .env - hoppar över live-anrop.")
        print("Hämta nyckel: https://deepmind.google.com/science/alphagenome")
        return 0

    print("\nSkapar klient och gör ett minimalt anrop...")
    model = client_module.create(api_key)
    print(f"Klient: {type(model)}")
    print("Metoder:")
    for name in sorted(n for n in dir(model) if not n.startswith("_")):
        print(f"  {name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
