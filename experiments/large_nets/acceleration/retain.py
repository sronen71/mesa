"""Build a diagnostic expansion that retains every represented nuclide."""

from pathlib import Path
import re


def net_species(target: Path):
    """Read one explicit add_isos_and_reactions network in file order."""
    text = "\n".join(row.split("!")[0] for row in target.read_text().splitlines())
    body = re.fullmatch(r"\s*add_isos_and_reactions\(([^()]*)\)\s*", text)
    if not body:
        raise ValueError("Expected one add_isos_and_reactions list")
    species = []
    for row in body[1].splitlines():
        parts = row.split()
        if not parts:
            continue
        if len(parts) == 1:
            species.append(parts[0])
        elif len(parts) == 3:
            species.extend(parts[0] + str(i) for i in range(int(parts[1]), int(parts[2]) + 1))
        else:
            raise ValueError(f"Unsupported network row {row}")
    if not species or len(set(species)) != len(species):
        raise ValueError("Empty or duplicate nuclide list")
    return species


def retained_network(model: Path, target: Path, destination: Path):
    """Only for test-suite models and simple MESA add_isos_and_reactions lists."""
    n = 0
    with model.open() as source:
        for line in source:
            tokens = line.split()
            if tokens[:1] == ["species"]:
                n = int(tokens[1])
            if n and tokens[:2] == ["lnd", "lnT"]:
                old = tokens[-n:]
                break
        else:
            raise ValueError("No saved abundance columns")
    species = net_species(target)
    missing = set(old) - set(species)
    if "h1" in species:
        missing.discard("prot")
    # Fill any gap to the nearest isotope of the same element, so the
    # retained species has a chain of possible neutron captures.
    additions = set()
    for name in missing:
        match = re.fullmatch(r"([a-z]+)(\d+)", name)
        if not match:
            raise ValueError(f"Unsupported nuclide {name}")
        symbol, mass = match[1], int(match[2])
        chain = [int(x[len(symbol) :]) for x in species if re.fullmatch(symbol + r"\d+", x)]
        if not chain:
            raise ValueError(f"Target lacks {symbol}")
        other = min(chain, key=lambda x: abs(x - mass))
        additions.update(f"{symbol}{i}" for i in range(min(mass, other), max(mass, other) + 1))
    species.extend(sorted(additions.difference(species)))
    if len(set(species)) != len(species):
        raise ValueError("Duplicate nuclide in network")
    destination.write_text("add_isos_and_reactions(\n" + "".join(f"   {k}\n" for k in species) + ")\n")
    return len(species)
