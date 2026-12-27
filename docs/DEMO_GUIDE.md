# Molevia research-beta demo

Molevia is a molecular exploration workspace for research and education.
This guide accompanies the real [README screenshots](../README.md#see-the-research-workspace)
and the [exported sample report](examples/aspirin-cox2-research-report.pdf).

## Before presenting

Start the frontend and backend using the README. Use your configured login;
keep credentials and login screens outside the capture. The demonstrated setup
was the owner's existing Brave session on the Mac at `http://localhost:3000`,
with the backend at `http://localhost:5001`. A cloud browser's localhost was not used.
Use public demonstration molecules only. No tunnel or public development-server
exposure is needed.

## Walkthrough

1. In **Command centre**, enter aspirin SMILES
   `CC(=O)OC1=CC=CC=C1C(=O)O`, select **COX2**, and click **Analyze**.
   Wait for the success banner. Inspect the compound and target information.
   The observed molecular weight was 180.16 g/mol, LogP 1.31 and QED 0.55.
   The observed MIIS was 59.7/100, with heuristic confidence 57%.
2. Click **Compare Candidates**. The active aspirin analysis is already included.
   Add name **Ethanol**, SMILES **CCO**, then click **Add & Rank**.
   In this walkthrough aspirin scored 59.7 and ethanol 58.7; the displayed
   drug-likeness components were 89 and 83. Both rows showed **Not evaluated**
   for affinity, docking and ADMET. Scores can depend on the code and supplied evidence.
3. Close the comparison and click **Generate AI Report**, or open **Research records**.
   Wait for compound analysis, then click **Generate / refresh report** inside
   the **Research report** panel. The page's **Generate Report** button fetches
   compound data; the panel button prepares the report text.
4. Select **Scientific report**. Check aspirin, COX2, the SMILES and descriptors:
   MW 180.16, LogP 1.31, TPSA 63.6 Å², HBD 1, HBA 3, rotatable bonds 2,
   Lipinski violations 0. A missing PubChem CID is displayed as **Not supplied**;
   do not replace it with an inferred value.
5. Click **Export PDF**, choose **Save as PDF**, and disable **Headers and footers**.
   Confirm one A4 page and save. Read the methods and limitations before presenting.
   The **Download .csv**, **Download .json** and **Download .md** buttons provide
   structured exports. Generate the panel report before downloading Markdown.

## What to say about the science

“These are calculated descriptors and exploratory rules. MIIS and confidence
are heuristic; internal gate labels do not establish binding. Missing evidence
remains unevaluated. The report makes no measured binding, toxicity, safety,
bioavailability or clinical-utility conclusion. Native docking is not executed.”

The separate BindingDB ExtraTrees **pKi** baseline is not integrated into this
app or report. Its reproduced held-out MAE was 0.6774, RMSE 0.8927, Spearman
0.7240 and empirical interval coverage 94.23%. Reproduction of the internal
experiment is not independent external validation.

Legacy dashboard rationale, insight and copilot panels still contain unsupported
binding-pose, residue, toxicity and confidence wording. Do not narrate those as
findings. The targeted captures are not an endorsement of every dashboard panel.
See the [readiness record](FINAL_PRODUCT_READINESS.md#portfolio-walkthrough--2026-12-26).

## Recording script and captured demo

**A native Mac recording is now available:** [silent edited demo](demo/molevia-research-demo.mp4). The owner started recording and the agent operated the app. Setup/debugger footage, save dialogs and audio were removed. The original fallback below describes the earlier tool limitation. The available computer API supported native
accessibility controls, screenshots and audio recording, with no screen-video
recording method. The following is a script for a future recording, not footage.

| Time | App action | Narration |
| --- | --- | --- |
| 0–10 s | Show the analysis inputs, already signed in | “Molevia is a research-beta molecular exploration workspace.” |
| 10–30 s | Analyze aspirin with COX2; pause on descriptors | “Structure-derived properties support exploration. MIIS and confidence are heuristic.” |
| 30–55 s | Compare Candidates → add Ethanol / CCO → Add & Rank | “Each molecule receives its own descriptor-derived score. Affinity, docking and ADMET evidence were not evaluated.” |
| 55–80 s | Close comparison → Research records → Generate / refresh report | “The report records methods, calculated values and the limits of the evidence.” |
| 80–100 s | Export PDF → Save as PDF, headers/footers off → save | “The exported report is one A4 page. It does not establish binding or safety. The separate BindingDB model is not used here.” |

Record only the app content region. Exclude browser tabs, profile/header details,
desktop, chat, notifications, credentials and developer tools. Inspect the final
file before publishing. Do not add a play button or video link until a real
recording has been reviewed and added.

## Capture provenance

Captured on 2026-12-26 from the actual local Brave app using its page-only
screenshot command. The native computer screenshot API returned solid grey
frames, so those frames were discarded. The saved page images were inspected
and cropped to exclude browser chrome, debugger panels and the profile header.
Pixels were cropped, not generated or retouched; no mock results were substituted.

The local running process's Git revision was not independently attested.
Repository main was verified at `4ba6b3b6e07194ef5d0adc5ed66e33858a8a3895`.
The PNG files and PDF are evidence of the observed local behavior, not a hosted
deployment or comprehensive acceptance test.
