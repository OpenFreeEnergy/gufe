# This code is part of OpenFE and is licensed under the MIT license.
# For details, see https://github.com/OpenFreeEnergy/gufe

import logging
import warnings

# openff complains about oechem being missing, shhh
logger = logging.getLogger("openff.toolkit")
logger.setLevel(logging.ERROR)
from typing import Any

import numpy as np
from openff.units import Quantity
from openff.units import unit as offunit
from rdkit import Chem

from ..molhashing import deserialize_numpy, serialize_numpy
from ..utils import _get_bonds
from .explicitmoleculecomponent import ExplicitMoleculeComponent

_INT_TO_ATOMCHIRAL = {
    0: Chem.rdchem.ChiralType.CHI_UNSPECIFIED,
    1: Chem.rdchem.ChiralType.CHI_TETRAHEDRAL_CW,
    2: Chem.rdchem.ChiralType.CHI_TETRAHEDRAL_CCW,
    3: Chem.rdchem.ChiralType.CHI_OTHER,
}
# support for non-tetrahedral stereo requires rdkit 2022.09.1+
if hasattr(Chem.rdchem.ChiralType, "CHI_TETRAHEDRAL"):
    _INT_TO_ATOMCHIRAL.update(
        {
            4: Chem.rdchem.ChiralType.CHI_TETRAHEDRAL,
            5: Chem.rdchem.ChiralType.CHI_ALLENE,
            6: Chem.rdchem.ChiralType.CHI_SQUAREPLANAR,
            7: Chem.rdchem.ChiralType.CHI_TRIGONALBIPYRAMIDAL,
            8: Chem.rdchem.ChiralType.CHI_OCTAHEDRAL,
        }
    )
_ATOMCHIRAL_TO_INT = {v: k for k, v in _INT_TO_ATOMCHIRAL.items()}


_INT_TO_BONDTYPE = {
    0: Chem.rdchem.BondType.UNSPECIFIED,
    1: Chem.rdchem.BondType.SINGLE,
    2: Chem.rdchem.BondType.DOUBLE,
    3: Chem.rdchem.BondType.TRIPLE,
    4: Chem.rdchem.BondType.QUADRUPLE,
    5: Chem.rdchem.BondType.QUINTUPLE,
    6: Chem.rdchem.BondType.HEXTUPLE,
    7: Chem.rdchem.BondType.ONEANDAHALF,
    8: Chem.rdchem.BondType.TWOANDAHALF,
    9: Chem.rdchem.BondType.THREEANDAHALF,
    10: Chem.rdchem.BondType.FOURANDAHALF,
    11: Chem.rdchem.BondType.FIVEANDAHALF,
    12: Chem.rdchem.BondType.AROMATIC,
    13: Chem.rdchem.BondType.IONIC,
    14: Chem.rdchem.BondType.HYDROGEN,
    15: Chem.rdchem.BondType.THREECENTER,
    16: Chem.rdchem.BondType.DATIVEONE,
    17: Chem.rdchem.BondType.DATIVE,
    18: Chem.rdchem.BondType.DATIVEL,
    19: Chem.rdchem.BondType.DATIVER,
    20: Chem.rdchem.BondType.OTHER,
    21: Chem.rdchem.BondType.ZERO,
}
_BONDTYPE_TO_INT = {v: k for k, v in _INT_TO_BONDTYPE.items()}
_INT_TO_BONDSTEREO = {
    0: Chem.rdchem.BondStereo.STEREONONE,
    1: Chem.rdchem.BondStereo.STEREOANY,
    2: Chem.rdchem.BondStereo.STEREOZ,
    3: Chem.rdchem.BondStereo.STEREOE,
    4: Chem.rdchem.BondStereo.STEREOCIS,
    5: Chem.rdchem.BondStereo.STEREOTRANS,
    6: Chem.rdchem.BondStereo.STEREOATROPCW,
    7: Chem.rdchem.BondStereo.STEREOATROPCCW,
}
_BONDSTEREO_TO_INT = {v: k for k, v in _INT_TO_BONDSTEREO.items()}

# following the numbering in rdkit
_INT_TO_HYBRIDIZATION = {
    0: Chem.rdchem.HybridizationType.UNSPECIFIED,
    1: Chem.rdchem.HybridizationType.S,
    2: Chem.rdchem.HybridizationType.SP,
    3: Chem.rdchem.HybridizationType.SP2,
    4: Chem.rdchem.HybridizationType.SP3,
    5: Chem.rdchem.HybridizationType.SP2D,
    6: Chem.rdchem.HybridizationType.SP3D,
    7: Chem.rdchem.HybridizationType.SP3D2,
    8: Chem.rdchem.HybridizationType.OTHER,
}
_HYBRIDIZATION_TO_INT = {v: k for k, v in _INT_TO_HYBRIDIZATION.items()}


def _setprops(obj, d: dict) -> None:
    # add props onto rdkit "obj" (atom/bond/mol/conformer)
    # props are guaranteed one of Bool, Int, Float or String type
    for k, v in d.items():
        if isinstance(v, bool):
            obj.SetBoolProp(k, v)
        elif isinstance(v, int):
            obj.SetIntProp(k, v)
        elif isinstance(v, float):
            obj.SetDoubleProp(k, v)
        else:  # isinstance(v, str):
            obj.SetProp(k, v)


class SmallMoleculeComponent(ExplicitMoleculeComponent):
    """
    :class:`Component` representing a small molecule, used for ligands and cofactors.

    This class supports reading/writing to the ``.sdf`` format, which is suited to
    smaller molecules. Ligands in a free energy calculation are represented with this class,
    along with cofactors.

    The name can be explicitly set by the ``name`` keyword argument on create,
    or implicitly set based on the tags in the input molecular representation
    (if supported, as with RDKit). If not explicitly set on creation, the molecule
    will first look for an OpenFE-specific tag ``ofe-name``, and if that doesn't exist,
    for a commonly-used naming tag (e.g., the ``_Name`` property for RDKit
    molecules). If no name is found, the empty string is used.

    Parameters
    ----------
    rdkit : |rdkit.mol|
        rdkit representation of the molecule
    name : str, optional
        A human readable tag for this molecule.  This name will be used in the hash.

    Note
    ----
    This class is a read-only representation of a molecule, if you want to
    edit the molecule do this in an appropriate toolkit **before** creating
    an instance from this class.
    """

    def to_sdf(self) -> str:
        """Create a string based on SDF.

        See Also
        --------
        :meth:`.from_sdf_string` : create an object from the output of this
        """
        # https://sourceforge.net/p/rdkit/mailman/message/27518272/
        mol = self.to_rdkit()
        sdf = [Chem.MolToMolBlock(mol)]
        for prop in mol.GetPropNames():
            val = mol.GetProp(prop)
            sdf.append(f">  <{prop}>\n{val}\n")
        sdf.append("$$$$\n")
        return "\n".join(sdf)

    @classmethod
    def from_sdf_string(cls, sdf_str: str):
        """Create `:class:SmallMoleculeComponent` from SDF-formatted string.

        Parameters
        ----------
        sdf_str : str
            input string in SDF format

        Returns
        -------
        :class:`.SmallMoleculeComponent` :
            the deserialized molecule
        """
        supp = Chem.SDMolSupplier()
        supp.SetData(sdf_str, removeHs=False)
        return cls._from_sdf_supplier(supp)

    @classmethod
    def from_sdf_file(cls, filename: str):
        """Create ``SmallMoleculeComponent`` from SDF file.

        Parameters
        ----------
        filename : str
            name of SDF file

        Returns
        -------
        :class:`.SmallMoleculeComponent` :
            the deserialized molecule
        """
        # technically, we allow file-like objects
        supp = Chem.SDMolSupplier(str(filename), removeHs=False)
        return cls._from_sdf_supplier(supp)

    @classmethod
    def _from_sdf_supplier(cls, supp):
        """
        Internal mechanism used by both from_sdf_string and from_sdf_file.
        """
        mol = next(supp)
        if mol is None:
            raise ValueError("Unable to load SmallMoleculeComponent")

        # ensure that there's only one molecule in the file
        try:
            _ = next(supp)
        except StopIteration:
            pass
        else:
            # TODO: less generic exception type here
            raise RuntimeError("SDF contains more than 1 molecule")

        return cls(rdkit=mol)  # name is obtained automatically

    def to_openff(self):
        """OpenFF Toolkit Molecule representation of this molecule

        Note
        ----
        This is a copy of this object, and modifying the OpenFF copy does not alter the original object.
        The OpenFF Toolkit is an optional dependency.
        """
        try:
            from openff.toolkit.topology import Molecule as OFFMolecule
        except ModuleNotFoundError as exc:
            if exc.name not in {"openff", "openff.toolkit", "openff.toolkit.topology"}:
                # Don't hide an unrelated import error
                raise
            raise ModuleNotFoundError(
                "SmallMoleculeComponent.to_openff() requires the optional OpenFF Toolkit. "
                "Install it with 'conda install -c conda-forge openff-toolkit-base'."
            ) from exc

        m = OFFMolecule.from_rdkit(self._rdkit, allow_undefined_stereo=True, hydrogens_are_explicit=True)
        m.name = self.name

        return m

    @property
    def partial_charges(self) -> Quantity | None:
        """Partial charges of this molecule, if any are present.

        Returns
        -------
        openff.units.Quantity | None
            Array of per-atom partial charges in units of elementary charge,
            or ``None`` if the molecule has no partial charges.

        Note
        ----
        Charges are read from the per-atom ``PartialCharge`` properties of the
        underlying RDKit molecule.
        """
        atoms = list(self._rdkit.GetAtoms())

        # _check_partial_charges already enforces upon initialization that if any atom has the
        # property, all atoms must have it.
        if not all(atom.HasProp("PartialCharge") for atom in atoms):
            return None

        charges = np.array([atom.GetDoubleProp("PartialCharge") for atom in atoms], dtype=np.float64)
        return Quantity(charges, offunit.elementary_charge)

    @classmethod
    def from_openff(cls, openff, name: str = ""):
        """Construct from an OpenFF toolkit Molecule"""
        return cls(openff.to_rdkit(), name=name)

    def _to_dict(self) -> dict:
        """Serialize to dict representation"""
        # in a perfect world we'd use ToBinary()
        # but this format slowly evolves, so the future hash of a SMC could change if rdkit were updated
        # this is based on that method, with some irrelevant fields cut out

        output: dict[str, Any] = {}

        atoms = []
        for atom in self._rdkit.GetAtoms():
            atoms.append(
                (
                    atom.GetAtomicNum(),
                    atom.GetIsotope(),
                    atom.GetFormalCharge(),
                    atom.GetIsAromatic(),
                    _ATOMCHIRAL_TO_INT[atom.GetChiralTag()],
                    atom.GetAtomMapNum(),
                    atom.GetPropsAsDict(includePrivate=False),
                    _HYBRIDIZATION_TO_INT[atom.GetHybridization()],
                )
            )
        output["atoms"] = atoms

        bonds = []
        for bond in _get_bonds(self._rdkit):
            bonds.append(
                (
                    bond.GetBeginAtomIdx(),
                    bond.GetEndAtomIdx(),
                    _BONDTYPE_TO_INT[bond.GetBondType()],
                    _BONDSTEREO_TO_INT[bond.GetStereo()],
                    bond.GetPropsAsDict(includePrivate=False),
                )
            )
        output["bonds"] = bonds

        conf = self._rdkit.GetConformer()
        output["conformer"] = (
            serialize_numpy(conf.GetPositions()),
            conf.GetPropsAsDict(includePrivate=False),
        )

        output["molprops"] = self._rdkit.GetPropsAsDict(includePrivate=False)

        # Store PDBResidueInfo
        residue_info: list[dict | None] = []
        for atom in self._rdkit.GetAtoms():
            info = atom.GetPDBResidueInfo()
            if info is None:
                residue_info.append(None)
            else:
                residue_info.append(
                    {
                        "residue_name": info.GetResidueName(),
                        "residue_number": info.GetResidueNumber(),
                        "chain_id": info.GetChainId(),
                    }
                )

        if any(ri is not None for ri in residue_info):
            output["residue_info"] = residue_info

        return output

    @classmethod
    def _from_dict(cls, d: dict):
        """Deserialize from dict representation"""
        m = Chem.Mol()
        em = Chem.EditableMol(m)

        for atom in d["atoms"]:
            a = Chem.Atom(atom[0])
            a.SetIsotope(atom[1])
            a.SetFormalCharge(atom[2])
            a.SetIsAromatic(atom[3])
            a.SetChiralTag(_INT_TO_ATOMCHIRAL[atom[4]])
            a.SetAtomMapNum(atom[5])
            _setprops(a, atom[6])
            try:
                a.SetHybridization(_INT_TO_HYBRIDIZATION[atom[7]])
            except IndexError:
                warnings.warn(
                    "The atom hybridization data was not found and has been set to unspecified. This can be"
                    " fixed by recreating the SmallMoleculeComponent from the rdkit molecule after running "
                    "sanitization."
                )
                pass

            em.AddAtom(a)

        for bond in d["bonds"]:
            em.AddBond(bond[0], bond[1], _INT_TO_BONDTYPE[bond[2]])
            # other fields are applied onto the ROMol

        m = em.GetMol()

        for bond, b in zip(d["bonds"], _get_bonds(m)):
            b.SetStereo(_INT_TO_BONDSTEREO[bond[3]])
            _setprops(b, bond[4])

        # Restore PDBResidueInfo
        residue_info = d.get("residue_info")
        if residue_info is not None:
            for atom, ri in zip(m.GetAtoms(), residue_info):
                if ri is None:
                    continue
                info = Chem.AtomPDBResidueInfo()
                info.SetResidueName(ri["residue_name"])
                info.SetResidueNumber(ri["residue_number"])
                info.SetChainId(ri["chain_id"])
                atom.SetPDBResidueInfo(info)

        pos = deserialize_numpy(d["conformer"][0])
        c = Chem.Conformer(m.GetNumAtoms())
        for i, p in enumerate(pos):
            c.SetAtomPosition(i, p)
        _setprops(c, d["conformer"][1])
        m.AddConformer(c)

        _setprops(m, d["molprops"])

        m.UpdatePropertyCache()

        return cls(rdkit=m)

    def copy_with_replacements(self, **replacements):
        # this implementation first makes a copy with the name replaced
        # only, then does any other replacements that are necessary
        if "name" in replacements:
            name = replacements.pop("name")
            dct = self._to_dict()
            dct["molprops"]["ofe-name"] = name
            obj = self._from_dict(dct)
        else:
            obj = self

        return super(SmallMoleculeComponent, obj).copy_with_replacements(**replacements)
