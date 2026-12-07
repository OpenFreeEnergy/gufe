===============
CHANGELOG
===============

.. current developments


v1.13.2
====================

**Added:**

* Improved performance for ``ExternalStorage`` objects (such as ``filestorage`` and ``memorystorage``) membership tests.
  Practically, this means that ``fname in filestorage`` is now equivalent to ``filestorage.exists(fname)`` (`PR #855 <https://github.com/OpenFreeEnergy/gufe/pull/855/>`_).

* Added a ``partial_charges`` property to ``SmallMoleculeComponent`` which
  returns the molecule's partial charges (or ``None`` if there are none) (`PR #851 <https://github.com/OpenFreeEnergy/gufe/pull/851/>`_).


v1.13.1
====================

**Fixed:**

* Fixed FileStorage iteration so that hidden files are not included (`PR #841 <https://github.com/OpenFreeEnergy/gufe/pull/841>`_).
* Performance fix: serializing and deserializing ``ProteinComponent``\s and subclasses such as ``SolvatedPDBComponent`` and ``ProteinMembraneComponent`` is now much faster, as is converting them to OpenMM topologies; ``SmallMoleculeComponent`` serialization and mapping visualization benefit likewise.
  The time taken to walk a whole molecule's bonds is now linear rather than quadratic in the number of bonds, since ``Mol.GetBonds()`` is no longer used to do so (`PR #834 <https://github.com/OpenFreeEnergy/gufe/pull/834>`_).
* Performance fix: deserializing a ``SolvatedPDBComponent`` or ``ProteinMembraneComponent`` no longer builds a throwaway intermediate ``ProteinComponent``, halving the number of whole-object serializations a deserialization costs (`PR #834 <https://github.com/OpenFreeEnergy/gufe/pull/834>`_).



v1.13.0
====================

**Added:**

* ``LigandAtomMapping.heavy_atom_componentA_to_componentB`` property to get a mapping of heavy atoms only between the components (`PR #826 <https://github.com/OpenFreeEnergy/gufe/pull/826>`_).
* ``LigandAtomMapping.get_heavy_atom_mapping_ratio`` method to get the ratio of alchemical to mapped heavy atoms between the components (`PR #826 <https://github.com/OpenFreeEnergy/gufe/pull/826>`_).
* ProteinComponent and derived classes (SolvatedPDBComponent and ProteinMembraneComponent) will raise an error during validation (``validate()``) if the protein structure has missing residues without capping groups (`PR #821 <https://github.com/OpenFreeEnergy/gufe/pull/821>`_).
* Added support for Pydantic 2.13 and Python 3.14 (`PR #808 <https://github.com/OpenFreeEnergy/gufe/pull/808>`_).
* ``SmallMoleculeComponent`` serialization now preserves per-atom PDB residue information (residue name, number and chain ID) across ``to_dict``/ ``from_dict``.
  Residue names set on a component are retained through round-tripping (`PR #811 <https://github.com/OpenFreeEnergy/gufe/pull/811>`_).

**Changed:**

* ``FileStorage`` objects now create ``root_dir`` upon initialization by default.
  To replicate previous behavior, pass ``exists_okay=True`` (`PR #827 <https://github.com/OpenFreeEnergy/gufe/pull/827>`_).
* Protocols no longer require ``mapping`` as an argument, by default ``mapping=None`` (`PR #809 <https://github.com/OpenFreeEnergy/gufe/pull/809/>`_).

**Deprecated:**

* Dropped support for Python 3.11 (`PR #808 <https://github.com/OpenFreeEnergy/gufe/pull/808>`_).

**Removed:**

* Removed ``LigandNetwork.to_rbfe_alchemical_network()`` (`PR #819 <https://github.com/OpenFreeEnergy/gufe/pull/819>`_).

**Fixed:**

* When creating a pydantic JSON serialization schema, for a ``settings`` (e.g. ``OpenMMSystemGeneratorFFSettings.model_json_schema(mode="serialization")``), default settings that contain ``openff.units`` are now included (`PR #808 <https://github.com/OpenFreeEnergy/gufe/pull/808>`_).



v1.12.0
====================

**Added:**

* Added support for Python 3.14 (`PR #796 <https://github.com/OpenFreeEnergy/gufe/pull/796>`_).
* Unpickling gufe tokenizables now supports the gufe token registry (`PR #797 <https://github.com/OpenFreeEnergy/gufe/pull/797>`_).
* ``Transformation`` and ``NonTransformation`` classes now have a ``metadata`` property.
  This property is a dictionary with ``str`` keys mapping to any values with a ``gufe`` serializable type (`PR #789 <https://github.com/OpenFreeEnergy/gufe/pull/789>`_).

**Deprecated:**

* The removal timeline for the already-deprecated
  ``LigandNetwork.to_rbfe_alchemical_network()`` has been updated from
  gufe v2.0 to gufe v1.13.0 (`PR #793 <https://github.com/OpenFreeEnergy/gufe/pull/793>`_).

**Fixed:**

* Normalized serialized ``pathlib.PosixPath`` objects to use the public ``pathlib`` module name while continuing to read the Python 3.13 ``pathlib._local`` form (`PR #796 <https://github.com/OpenFreeEnergy/gufe/pull/796>`_).
* Fixed pickling of ``SmallMoleculeComponent``/ ``ExplicitMoleculeComponent`` objects so RDKit molecule properties, such as ``_Name``, are preserved across serialization round-trips.
  This will fix issues from using multiprocessing with these objects (`PR #797 <https://github.com/OpenFreeEnergy/gufe/pull/797>`_).
* ``Transformations`` and ``NonTransformations`` now call the initialization of the parent ``TransformationBase``.
  This fix doesn't affect behavior of the classes as implemented in gufe, but may affect external classes that inherit from them (`PR #798 <https://github.com/OpenFreeEnergy/gufe/pull/798>`_).


v1.11.0
====================

**Added:**

* Added reusable 3D ligand atom mapping visualization helpers, ``display_mapping_3d()`` and ``display_mappings_3d()``, to ``gufe.visualization.mapping_visualization``.
  ``LigandAtomMapping.view_3d()`` now uses the shared ``display_mapping_3d()`` helper internally (`PR #748 <https://github.com/OpenFreeEnergy/gufe/pull/748>`_).



v1.10.0
====================

**Added:**

* Added transparent support for compressed PDB and PDBx/mmCIF loading in ``ProteinComponent`` and ``SolvatedPDBComponent``, including file-like binary streams, via ``from_pdb_file()`` and ``from_pdbx_file()`` (`PR #777 <https://github.com/OpenFreeEnergy/gufe/pull/777>`_).

* Added ``gufe.utils.magic_open()`` for opening plain-text or compressed text inputs through a single interface, with support for paths as well as binary and text streams (`PR #777 <https://github.com/OpenFreeEnergy/gufe/pull/777>`_).




v1.9.0
====================

**Added:**

* Added a how-to guide for defining a custom ``Component`` (`PR #667 <https://github.com/OpenFreeEnergy/gufe/pull/667>`_).
* Added a ``.validate()`` method to gufe Components (`PR #732 <https://github.com/OpenFreeEnergy/gufe/pull/732>`_).
* ``gufe.protocol.protocoldag.execute_DAG`` now has the ability to resume DAG execution by passing in a path for results caching into ``cache_basedir`` (`PR #738 <https://github.com/OpenFreeEnergy/gufe/pull/738>`_).
* Added two new Components, a ``SolvatedPDBComponent`` for explicitly solvated systems, including periodic box vectors, and a ``ProteinMembraneComponent`` that inherits from ``SolvatedPDBComponent`` and can be used downstream for type checking of solvated protein membrane appropriate settings (`PR #635 <https://github.com/OpenFreeEnergy/gufe/pull/635>`_).
* Added a ``ComponentValidationError`` type to be used specifically when ``Component.validate()``  fails (`PR #766 <https://github.com/OpenFreeEnergy/gufe/pull/766>`_).

**Changed:**

* Sped up the counting of the number of water molecules in a SolvatedPDBComponent (`PR #751 <https://github.com/OpenFreeEnergy/gufe/pull/751>`_).
* ``amber/lipid17_merged.xml`` is now defined by default in forcefield list in :class:`OpenMMSystemGeneratorFFSettings` (`PR #767 <https://github.com/OpenFreeEnergy/gufe/pull/767>`_).



v1.8.0
====================

**Added:**

* Added ``__iter__`` to the ``ExternalStorage`` class. This makes it easier to iterate through all the files in a storage object (`PR #657 <https://github.com/OpenFreeEnergy/gufe/pull/657>`_).
* ``AlchemicalArchive`` for exporting ``AlchemicalNetwork``\s and their ``Transformation`` ``ProtocolDAGResult``\s (`PR #687 <https://github.com/OpenFreeEnergy/gufe/pull/687>`_).
* Added ``BaseSolventComponent``, a base class for solvated components (`PR #704 <https://github.com/OpenFreeEnergy/gufe/pull/704>`_).
* ``KeyedChain.decode_subchains(func)`` allows decoding constituent ``GufeTokenizable`` objects whenever the passed function evaluates to a truthy value when operating on the keyed dicts of those gufe tokenizables within the ``KeyedChain`` (`PR #634 <https://github.com/OpenFreeEnergy/gufe/pull/634>`_).
* ``KeyedChain.to_gufe`` now optionally accepts a dict-like object used for ``GufeTokenizable`` caching when decoding the ``KeyedChain``. This is useful when decoding multiple constituent ``GufeTokenizable`` objects from the same ``KeyedChain``. It is recommended to use ``KeyedChain.decode_subchains``, which automatically takes advantage of this feature, instead of this mechanism directly (`PR #634 <https://github.com/OpenFreeEnergy/gufe/pull/634>`_).

**Deprecated:**

* ``LigandNetwork.to_rbfe_alchemical_network()`` has been deprecated and will be removed in gufe v2.0 (`PR #726 <https://github.com/OpenFreeEnergy/gufe/pull/726>`_).

**Fixed:**

* Fixed a bug where ``GufeTokenizables`` using openff units of Celsius would throw a ``pint.errors.OffsetUnitCalculusError`` error when using MessagePack serialization (`PR #666 <https://github.com/OpenFreeEnergy/gufe/pull/666>`_).
* a ``ProtocolDAG`` created with ``ProtocolUnit``\s not explicitly represented on init now raises ``ProtocolDAGError`` (`PR #583 <https://github.com/OpenFreeEnergy/gufe/pull/583>`_).

v1.7.1
====================

**Fixed:**

* Fixed a bug where ``GufeTokenizables`` using openff units of Celsius would throw a ``pint.errors.OffsetUnitCalculusError`` error when using MessagePack serialization (`PR #666 <https://github.com/OpenFreeEnergy/gufe/pull/666>`_)

* Fixed a Pydantic deprecation warning when viewing ``Settings`` in an IPython display (such as a jupyter notebook (`PR #653 <https://github.com/OpenFreeEnergy/gufe/pull/666>`_).


v1.7.0
====================

**Added:**

* Added method ``LigandAtomMapping.get_alchemical_charge_difference()``. This replaces the functionality of the now-deprecated method ``openfe.utils.ligand_utils.get_alchemical_charge_difference()`` in ``openfe`` (`PR #602 <https://github.com/OpenFreeEnergy/gufe/pull/602>`_).
* Added method ``ChemicalSystem.contains()`` to check if a ``Component`` or ``Component`` type is present in the ``ChemicalSystem`` (`PR #608 <https://github.com/OpenFreeEnergy/gufe/pull/608>`_).
* Added method ``ChemicalSystem.get_components_of_type()`` to return a list of ``Component``\s that match the ``Component`` type in the ``ChemicalSystem`` (`PR #608 <https://github.com/OpenFreeEnergy/gufe/pull/608>`_).
* Added ``LigandAtomMapping.view_3d()`` method (previously implemented as ``openfe.utils.visualization_3D.view_mapping()`` (`PR #646 <https://github.com/OpenFreeEnergy/gufe/pull/646>`_).
* Added optional ``stderr`` and ``stdout`` arguments to ``gufe.protocols.protocoldag.execute_DAG()`` (`PR #600 <https://github.com/OpenFreeEnergy/gufe/pull/600>`_ and `PR #638 <https://github.com/OpenFreeEnergy/gufe/pull/638>`_).

**Changed:**

* The default short range cutoff ``nonbonded_cutoff`` in OpenMMSystemGeneratorFFSettings has been reduced to 0.9 nm in line with best practices. (`PR #648 <https://github.com/OpenFreeEnergy/gufe/pull/648>`_).
* The default small molecule force field version has been updated from openff-2.1.1 to openff-2.2.1 (`PR #601 <https://github.com/OpenFreeEnergy/gufe/pull/601>`_).
* ``FloatQuantity`` is no longer supported. Instead, use ``GufeQuantity`` and ``specify_quantity_units()`` to make a ``TypeAlias``. See `the how-to guide <https://gufe.openfree.energy/en/v1.7.0/how-tos/custom_quantities.html>`_ for a small example of how to define a custom ``Quantity``.(`PR #584 <https://github.com/OpenFreeEnergy/gufe/pull/584>`_).
* System generator setting ``nonbonded_cutoff`` no longer attempts to coerce ambiguous inputs to ``unit.nanometer``. Instead, a length unit is required, e.g. ``2.2 * unit.nanometer`` or ``"2.2 nm"`` (`PR #584 <https://github.com/OpenFreeEnergy/gufe/pull/584>`_).
* ``ThermoSettings`` parameters ``pressure`` and ``temperature`` no longer attempt to coerce ambiguous inputs to unts. Instead, the units must be passed explicitly, e.g. ``1.0 * units.bar`` or ``"1 bar"`` for pressure, and ``300 * unit.kelvin`` or ``"300 kelvin"`` for temperature (`PR #584 <https://github.com/OpenFreeEnergy/gufe/pull/584>`_ and `PR #637 <https://github.com/OpenFreeEnergy/gufe/pull/637>`_).


**Fixed:**

* We now ensure that all ``ProtocolUnit``\s in ``protocol_units`` for a ``ProtocolDAGResult`` are included in ``self._unit_result_mapping``, ensuring that calls to ``self.ok()`` do not raise a ``KeyError`` in cases where a ``ProtocolUnitResult`` was never executed for a given ``ProtocolUnit`` (`PR #622 <https://github.com/OpenFreeEnergy/gufe/pull/622>`_).
* Fixed bug where pdb files containing phosphorous would cause an error when creating a ``ProteinComponent`` (`PR #639 <https://github.com/OpenFreeEnergy/gufe/pull/639>`_)



v1.6.1
====================

**Changed:**

* ``ambertools`` is no longer a dependency (`PR #620 <https://github.com/OpenFreeEnergy/gufe/pull/620>_`)



v1.6.0
====================

**Added:**

* Added support for python 3.13, including support for serialization/deserialization between python 3.12 and 3.13 (`PR #577 <https://github.com/OpenFreeEnergy/gufe/pull/577>`_).

**Changed:**

* Consolidated the contents of ``gufe.custom_codecs`` and ``gufe.custom_json`` into the ``gufe.serialization.json`` module (`PR #532 <https://github.com/OpenFreeEnergy/gufe/pull/532>`_).



v1.5.0
====================

**Added:**

* Added support OpenMM 8.2 (PR `#539 <https://github.com/OpenFreeEnergy/gufe/pull/539>`_)



v1.4.1
====================

**Fixed:**

* Fixed a typo in the gufe 2D visualization code which affected bond highlighting (`PR #545 <https://github.com/OpenFreeEnergy/gufe/pull/545>`_)



v1.4.0
====================

**Added:**

* ``GufeTokenizable`` objects now have the ``to_msgpack`` and ``from_msgpack`` methods for MessagePack serialization and deserialization. `(PR #372) <https://github.com/OpenFreeEnergy/gufe/issues/372>`_
* ``Protocol`` objects now have the ``_validate`` abstract method and ``validate`` method. If ``_validate`` is implemented by a ``Protocol`` author, calls to ``validate`` will validate the inputs provided without needing to create a ``ProtocolDAG``. `(PR # 412) <https://github.com/OpenFreeEnergy/gufe/issues/412>`_

**Changed:**

* ``ProteinComponent.to_openmm_topology`` now also adds some OpenMM bond type information as objects, if detected. (#501)
* An expanded set of ions has been added to ``components/proteincomponent.py`` based on amber (https://github.com/Amber-MD/AmberClassic/blob/42e88bf9a2214ba008140280713a430f3ecd4a90/dat/leap/lib/atomic_ions.lib#L1C1-L68C6).
  ``ions_dict`` provides names and charges. Now, net charges for ions are taken from it,
  instead of ``GetDefaultValence()`` from ``rdkit.Chem.GetPeriodicTable()`` function.
* ``openff.models`` is no longer supported, so we now vendor it.
  This will not require any changes in user code.
  See `issue #397 <https://github.com/OpenFreeEnergy/openfe/issues/397>`_ and `PR #535 <https://github.com/OpenFreeEnergy/openfe/pull/535>`_ for more details.

**Fixed:**

* Fixed behavior of ``ProteinComponent.to_openmm_topology`` to correctly assign ``int`` or ``None`` types to bond order for OpenMM, instead of objects. (#501)



v1.3.0
====================

**Added:**

* Added ExecutionInterrupt, a special exception that does not get handled as a ``ProtocolUnitFailure``.

**Changed:**

* Nodes and edges are now sorted by inchikey before being added to a networkx graph in the ``LigandNetwork.graph`` property. This replaces gufekey sorting which is not stable between versions and should result in reproducible network generation.
* The message stating that partial charges are already present in an ``ExplicitMoleculeComponent`` is now included in ``logger.info``, rather than as a warning message. This should make output significantly less noisy for some users.
* ``Protocol`` subclasses now require that the ``_settings_cls``
  attribute is set to the intended ``SettingsBaseModel``
  subclass. This attribute is validated during ``Protocol``
  instantiation.
* ``GufeTokenizable.from_json`` now falls back to loading ``dict`` representation if ``from_keyed_chain`` fails
* ``ExplicitMoleculeComponent`` now uses ``GufeTokenizable`` ``to_json`` and ``from_json`` methods via inheritance

**Deprecated:**

* ``Transformation.dump``, ``Transformation.load`` are now deprecated, use ``Transformation.to_json`` and ``Transformation.from_json`` instead

**Fixed:**

* Fixed bug where an error was only being raised if the difference between the sum of partial charges and the small molecule's net charge was a positive value. Behavior has been fixed such that negative discrepancies now raise an error as well.
* Under some rare circumstances calling ``SmallMoleculeComponents.to_openff()`` may have led to hydrogens being re-assigned when converted to OpenFF Molecules (e.g. during Protocol execution). ``SmallMoleculeComponents`` now explicitly pass the ``hydrogens_are_explicit=True`` flag on OpenFF Molecule creation to avoid this issue.



v1.2.0
====================

**Added:**

* Added `Protocol` errors hierarchy
* Added `AtomMappingError`
* Added LigandNetwork.trim_graph
* Added warning when pickling an ``ExplicitMoleculeComponent`` that RDKit mol properties not preserved by default.
* JSON encoder now uses `zstandard compression <https://github.com/OpenFreeEnergy/gufe/pull/438>`_ .



v1.1.0
====================

**Added:**

* Use rever to manage changelog
* KeyedChain GufeTokenizable representation was added, allowing
  gufe objects to be deduplicated when serializing GufeTokenizables
  (PR #286).
* Added `to_json` and `from_json` convenience methods to GufeTokenizables
  to more easily convert to a JSON keyed chain representation (PR #368).

**Changed:**

* Minimum Python version has been raised to v3.10 (PR #340)

**Fixed:**

* Fixed an issue where partial charges were not being read from rdkit
  Molecules where atom level properties were not set. This occured
  mainly when reading from an SDF file with partial charge tags (PR #312).
* Fixed an issue where ProtocolDAG DAG order & keys were unstable /
  non-deterministic between processes under some circumstances (PR #315).
* Fixed a bug where edge annotations were lost when converting a ``LigandNetwork`` to graphml, all JSON codec types are now supported.
