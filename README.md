from rdkit import Chem
from rdkit.Chem import Draw, Descriptors, AllChem

# 1. Parse a molecule from SMILES
mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")  # Aspirin
print("Atoms:", mol.GetNumAtoms())
print("Bonds:", mol.GetNumBonds())

# 2. Compute molecular descriptors
mw   = Descriptors.MolWt(mol)
logp = Descriptors.MolLogP(mol)
hbd  = Descriptors.NumHDonors(mol)
hba  = Descriptors.NumHAcceptors(mol)
print(f"MW={mw:.2f}, LogP={logp:.2f}, HBD={hbd}, HBA={hba}")

# 3. Generate Morgan fingerprint (circular, radius=2)
fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
print("Fingerprint length:", len(fp))

# 4. Compute Tanimoto similarity between two molecules
mol2 = Chem.MolFromSmiles("CC(=O)O")  # Acetic acid
fp2  = AllChem.GetMorganFingerprintAsBitVect(mol2, radius=2, nBits=2048)

from rdkit import DataStructs
sim = DataStructs.TanimotoSimilarity(fp, fp2)
print(f"Tanimoto similarity: {sim:.3f}")

# 5. Draw the molecule (saves as PNG)
Draw.MolToFile(mol, "aspirin.png", size=(300, 300))
print("Image saved.")
