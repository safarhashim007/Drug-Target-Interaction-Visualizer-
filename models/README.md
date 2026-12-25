# ML & Docking Engine Registry & Model Integration Guide 🧠💊

This directory (`models/`) serves as the centralized weight registry for machine learning models and 3D molecular docking binaries.

The platform automatically detects, loads, and executes pre-trained models and docking engines at runtime using `ai/model_loader.py` and `ai/docking.py`.

---

## 📁 Supported Model Filenames & Artifact Formats

To replace the default placeholder heuristics with your own trained models, place your model binaries in this directory using the standard naming conventions below:

| Property / Endpoint | Target Model Filename | Supported Formats | Expected Model Output |
| :--- | :--- | :--- | :--- |
| **Aqueous Solubility ($LogS$)** | `solubility.joblib` / `.pkl` / `.onnx` | Joblib, Pickle, ONNX | Continuous float score ($LogS$) |
| **Blood-Brain Barrier (BBB)** | `bbb.joblib` / `.pkl` / `.onnx` | Joblib, Pickle, ONNX | Binary string (`BBB+`, `BBB-`) or class probability |
| **Human Intestinal Absorption (HIA)** | `hia.joblib` / `.pkl` / `.onnx` | Joblib, Pickle, ONNX | Multi-class label (`High`, `Medium`, `Low`) |
| **Ames Mutagenicity** | `ames.joblib` / `.pkl` / `.onnx` | Joblib, Pickle, ONNX | Binary string (`Toxic`, `Non-toxic`) or class probability |
| **hERG Cardiotoxicity** | `herg.joblib` / `.pkl` / `.onnx` | Joblib, Pickle, ONNX | Binary string (`Risk`, `No Risk`) or class probability |
| **Oral Bioavailability** | `bioavailability.joblib` / `.pkl` / `.onnx` | Joblib, Pickle, ONNX | Continuous percentage float (0.0 to 100.0) |
| **Drug-Target Binding Affinity** | `binding_affinity.joblib` / `.pkl` / `.onnx` | Joblib, Pickle, ONNX | Continuous logarithmic affinity score ($pK_d / pK_i$) |
| **Molecular Docking Engine** | AutoDock Vina CLI / GNINA CLI / DiffDock | Native Binary / PyTorch | Docked 3D PDBQT / SDF pose + $\Delta G$ (kcal/mol) |

---

## 🧬 Instructions for Replacing AutoDock Vina with GNINA or GPU Docking Engines

To enable **GNINA Convolutional Neural Network Docking** or **DiffDock GPU Neural Docking**:

1. Install GNINA or DiffDock binary/environment:
   ```bash
   # Example: Download GNINA binary
   wget https://github.com/gnina/gnina/releases/download/v1.0.3/gnina
   chmod +x gnina
   ```
2. Subclass `DockingEngine` in `ai/docking.py`:
   ```python
   from ai.docking import DockingEngine

   class CustomGninaEngine(DockingEngine):
       def dock(self, receptor_pdbqt: str, ligand_pdbqt: str, grid_box: dict) -> dict:
           # Call subprocess.run(['./gnina', '--receptor', ..., '--ligand', ...])
           return {
               "binding_energy": -9.8,
               "pose_rank": 1,
               "confidence": 0.94,
               "engine": "GNINA CNN v1.0.3 (GPU)",
           }
   ```
3. Set `engine="gnina"` in request body to `POST /api/v1/dock-molecule`.

## Artifact trust boundary

The application does not support raw `.pkl` files. Joblib artifacts are loaded only from the configured model directory; joblib is also a deserialization format capable of executing code. Only trusted, administrator-controlled artifacts should be installed there. Do not accept user-uploaded serialized models or make this directory writable by untrusted processes.
