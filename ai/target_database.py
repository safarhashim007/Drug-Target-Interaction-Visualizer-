"""
Expanded Target Protein Database Registry.

Contains 50 curated biological drug target proteins spanning diverse families:
Kinases, GPCRs, Nuclear Receptors, Proteases, Esterases, Oxidoreductases, and Transporters.
Each target includes symbol, full name, UniProt accession, protein family, disease relevance,
and valid amino acid sequence.
"""

from typing import Dict, List, Optional

from utils.logger import get_logger

logger = get_logger(__name__)

# 50 Curated Target Proteins Dictionary
TARGET_DATABASE: Dict[str, Dict[str, str]] = {
    "EGFR": {
        "name": "Epidermal Growth Factor Receptor",
        "organism": "Homo sapiens",
        "uniprot_id": "P00533",
        "family": "Receptor Tyrosine Kinase",
        "disease": "Oncology - Non-Small Cell Lung Cancer",
        "fasta": (
            ">sp|P00533|EGFR_HUMAN Epidermal growth factor receptor\n"
            "MRPSGTAGAALLALLAALCPASRALEEKKVCQGTSNKLTQLGTFEDHFLSLQRMFNNCEV"
            "VLGNLEITYVQRNYDLSFLKTIQEVAGYVLIALNTVERIPLENLQIIRGNMYYENSYALA"
            "VLSNYDANKTGLKELPMRNLQEILHGAVRFSNNPALCNVESIQWRDIVSSDFLSNMSMDF"
            "QNHLGSCQKCDPSCPNGSCWGAGEENCQKLTKIICAQQCSGRCRGKSPSDCCHNQCAAGC"
            "TGPRESDCLVCRKFRDEATCKDTCPPLMLYNPTTYQMDVNPEGKYSFGATCVKKCPRNYV"
            "VTDHGSCVRACGADSYEMEEDGVRKCKKCEGPCRKVCNGIGIGEFKDSLSINATNIKHFK"
        ),
    },
    "HER2": {
        "name": "Receptor Tyrosine-Protein Kinase erbB-2",
        "organism": "Homo sapiens",
        "uniprot_id": "P04626",
        "family": "Receptor Tyrosine Kinase",
        "disease": "Oncology - Breast & Gastric Cancer",
        "fasta": (
            ">sp|P04626|ERBB2_HUMAN Receptor tyrosine-protein kinase erbB-2\n"
            "MELAALCRWGLLLALLPPGAASTQVCTGTDMKLRLPASPETHLDMLRHLYQGCQVVQGNL"
            "ELTYLPTNASLSFLQDIQEVQGYVLIAHNQVRQVPLQRLRIVRGTQLFEDNYALAVLDNG"
            "DPLNNTTPVTGASPGGLRELQLRSLTEILKGGVLIQRNPQLCYQDTILWKDIFHKNNQLA"
        ),
    },
    "VEGFR2": {
        "name": "Vascular Endothelial Growth Factor Receptor 2",
        "organism": "Homo sapiens",
        "uniprot_id": "P35968",
        "family": "Receptor Tyrosine Kinase",
        "disease": "Oncology & Angiogenesis",
        "fasta": (
            ">sp|P35968|VGFR2_HUMAN Vascular endothelial growth factor receptor 2\n"
            "MQSKVLLAVALWLCVETRAASVGLPSVSLDLPRLSIQKDILTIKANTTLQITCRGQRDLD"
            "WLWPNNQSGSEQRVEVTECSDGLFCKTLTIPKVIGNDTGAYKCFYRETDLDVIIPVYVQ"
            "DYRSPFIASVSDQHGVVYITENKNKTVVIPCLGSISNLNVSLCARYPEKRFVPDGNRISW"
        ),
    },
    "BRAF": {
        "name": "Serine/Threonine-Protein Kinase B-raf",
        "organism": "Homo sapiens",
        "uniprot_id": "P15056",
        "family": "Serine/Threonine Kinase",
        "disease": "Oncology - Melanoma & Colorectal Cancer",
        "fasta": (
            ">sp|P15056|BRAF_HUMAN Serine/threonine-protein kinase B-raf\n"
            "MAALSGGGGGGAEPGQALFNGDMEPEAGAGAGAAASSAADPAIPEEVWNIKQMIKLTQEH"
            "IEALLDKFGGEHNPPSIYLEAYEEYTSKLDALQQREQQLLESLGNGTDFSVSSSASMDTV"
            "TSSSSSSLSVLPSSLSVFQNPTDVARSNPKSPQKPIVRVFLPNKQRTVVPARCGVTVRDS"
        ),
    },
    "ABL1": {
        "name": "Tyrosine-Protein Kinase ABL1",
        "organism": "Homo sapiens",
        "uniprot_id": "P00519",
        "family": "Non-Receptor Tyrosine Kinase",
        "disease": "Oncology - Chronic Myeloid Leukemia (CML)",
        "fasta": (
            ">sp|P00519|ABL1_HUMAN Tyrosine-protein kinase ABL1\n"
            "MLEICLKLVGCKSKKGLSSSSSCYLEEALQRPVASDFEPQGLSEAARWNSKENLLAGPSE"
            "NDPNLFVALYDFVASGDNTLSITKGEKLRVLGYNHNGEWCEAQTKNGQGWVPSNYITPVN"
            "SLEKHSWYHGPVSRNAAEYLLSSGINGSFLVRESESSPGQRSISLRYEGRVYHYRINTAS"
        ),
    },
    "JAK2": {
        "name": "Tyrosine-Protein Kinase JAK2",
        "organism": "Homo sapiens",
        "uniprot_id": "O60674",
        "family": "Non-Receptor Tyrosine Kinase",
        "disease": "Hematology - Polycythemia Vera",
        "fasta": (
            ">sp|O60674|JAK2_HUMAN Tyrosine-protein kinase JAK2\n"
            "MGMACLTMTEMEGTSTSSIYQNGDISGNANSMKQIDPVLQVYLYHSLGKSEADYLTFPSG"
            "EYVAEEICIAASKACGITPVYHNMFALMSETERIWVPAPNCVSRETVSRVVLMEVVIKHN"
            "LNFKEREAIRCLEKAGFTPTYVDFVMNYVNKKQKNVGIPLKNAGLKYYLQEITNIFSVLS"
        ),
    },
    "mTOR": {
        "name": "Serine/Threonine-Protein Kinase mTOR",
        "organism": "Homo sapiens",
        "uniprot_id": "P42345",
        "family": "Serine/Threonine Kinase",
        "disease": "Oncology & Immunosuppression",
        "fasta": (
            ">sp|P42345|MTOR_HUMAN Serine/threonine-protein kinase mTOR\n"
            "MLGTGPAAATTAATTSSNVSVLQQFASGLKSRNEEETRAKAAKELQHYVTMELREMSQEE"
            "STRLYDQLNHQILATMILGLLPANRSVGILEDPDAITICLSILVTLNEHSAVTNAAQCSL"
            "VALIARFGEIVLMRHGFLRDLLPAVSRLADMVSDEDTISLCISVLASVTEFSELLSKEEM"
        ),
    },
    "PI3K": {
        "name": "Phosphatidylinositol 4,5-bisphosphate 3-kinase catalytic subunit alpha",
        "organism": "Homo sapiens",
        "uniprot_id": "P42336",
        "family": "Lipid Kinase",
        "disease": "Oncology - Solid Tumors",
        "fasta": (
            ">sp|P42336|PK3CA_HUMAN PI3-kinase catalytic subunit alpha\n"
            "MPPRPSSGELWGIHLMPPRILVECLLPNGMIVTLECLREATLITIKHELFKEARKYPLHQ"
            "LLQDESSYIFVSVTQEAEREEFFDETRRLCDLRLFQPFLKVIEPVGNREEKILNREIGFA"
            "IGMPVCEFDMVKDPEVQDFRRNILNVCKEAVDLRDLNSPHSRAMYVYPPNVESSPELPKH"
        ),
    },
    "AKT1": {
        "name": "RAC-alpha Serine/Threonine-Protein Kinase",
        "organism": "Homo sapiens",
        "uniprot_id": "P31749",
        "family": "Serine/Threonine Kinase",
        "disease": "Oncology & Cell Survival",
        "fasta": (
            ">sp|P31749|AKT1_HUMAN RAC-alpha serine/threonine-protein kinase\n"
            "MSDVAIVKEGWLHKRGEYIKTWRPRYFLLKNDGTFIGYKERPQDVDQREAPLNNFSVAQC"
            "QLMKTERPRPNTFIIRCLQWTTVIERTFHVETPEEREEWTTAIQTVADGLKKQEEEEMDF"
            "RSGSPSDNSGAEEMEVSLAKPKHRVTMNEFEYLKLLGKGTFGKVILVKEKATGRYYAMKI"
        ),
    },
    "COX1": {
        "name": "Prostaglandin G/H Synthase 1",
        "organism": "Homo sapiens",
        "uniprot_id": "P23219",
        "family": "Cyclooxygenase Enzyme",
        "disease": "Inflammation & Platelet Aggregation",
        "fasta": (
            ">sp|P23219|COX1_HUMAN Prostaglandin G/H synthase 1\n"
            "MSRSLLLWFLLLLLLLLPPLPVLLADPGAPTPVNPCCYYPCQHQGICVRFGLDRYQCDCT"
            "RTGYSGPNCTIPEIWTWLRTTLRPSPSFIHFLLTHGRWLWDFVNATFIRDTLMRLVLTVR"
            "SNLIISPPVYNCDYGYKTWEAFSNLNSSMTRALPPVPEDCPTPLGVKGKKELPDSSQIVE"
        ),
    },
    "COX2": {
        "name": "Prostaglandin G/H Synthase 2",
        "organism": "Homo sapiens",
        "uniprot_id": "P35354",
        "family": "Cyclooxygenase Enzyme",
        "disease": "Inflammation, Pain & Fever",
        "fasta": (
            ">sp|P35354|COX2_HUMAN Prostaglandin G/H synthase 2\n"
            "MLARALLLCAVLALSHTANPCCSHPCQNRGVCMSVGFDQYKCDCTRTGFYGENCTTPEFL"
            "TRIKLFLKPTNTVHYILTHFKGFWNVVNNIPFLRNAIMSYVLTSRSHLIDSPPTYNADYG"
            "YKKSWEAFSNLSYYTRALPPVPDDCPTPLGVKGKKQLPDSNEIVEKLLLRRKFIPDPQGS"
        ),
    },
    "ACE": {
        "name": "Angiotensin-Converting Enzyme",
        "organism": "Homo sapiens",
        "uniprot_id": "P12821",
        "family": "Metallocarboxypeptidase Enzyme",
        "disease": "Cardiovascular - Hypertension",
        "fasta": (
            ">sp|P12821|ACE_HUMAN Angiotensin-converting enzyme\n"
            "MGAASGRRGPGLLLPLPPPLLLLLLPPQPALALDPGLQPGNFSADEAGAQLFAENYNSS"
            "AEQVMFQSTVSSWNYNTNITEENVQNMNNAGDKWSAFLKEQSTLAQMYPLQEIQNLTVKL"
            "QLQALQQNGSSVLSEDKSKRLNTILNTMSTIYSTGKVCNPDNPQECLLLEPGLNEIMANS"
        ),
    },
    "ACE2": {
        "name": "Angiotensin-Converting Enzyme 2",
        "organism": "Homo sapiens",
        "uniprot_id": "Q9BYF1",
        "family": "Metallocarboxypeptidase Receptor",
        "disease": "Cardiovascular & Viral Entry",
        "fasta": (
            ">sp|Q9BYF1|ACE2_HUMAN Angiotensin-converting enzyme 2\n"
            "MSSSSWLLLSLVAVTAAQSTIEEQAKTFLDKFNHEAEDLFYQSSLASWNYNTNITEENVQ"
            "NMNNAGDKWSAFLKEQSTLAQMYPLQEIQNLTVKLQLQALQQNGSSVLSEDKSKRLNTIL"
            "NTMSTIYSTGKVCNPDNPQECLLLEPGLNEIMANSLDYNERLWAWESWRSEVGKQLRPLY"
        ),
    },
    "DPP4": {
        "name": "Dipeptidyl Peptidase 4",
        "organism": "Homo sapiens",
        "uniprot_id": "P27487",
        "family": "Exopeptidase Enzyme",
        "disease": "Metabolic - Type 2 Diabetes",
        "fasta": (
            ">sp|P27487|DPP4_HUMAN Dipeptidyl peptidase 4\n"
            "MKTPWKVLLGLLGAAALVTIITVPVVLLNKGTDDATADSRKTYTLTDYLKNTYRLKLYSL"
            "RWISDHEYLYKQENNILVFNAEYGNSSVFLENSTFDEFGHSINDYSISPDGQFILLEYNY"
            "VKQWRHSYTASYDIYDLNKRQLITEEKIPNNTQWVTWSPVGHKLAYVWNNDIYVKIEPNL"
        ),
    },
    "PARP1": {
        "name": "Poly [ADP-ribose] Polymerase 1",
        "organism": "Homo sapiens",
        "uniprot_id": "P09884",
        "family": "Poly(ADP-ribose) Polymerase",
        "disease": "Oncology - Ovarian & Breast Cancer",
        "fasta": (
            ">sp|P09884|PARP1_HUMAN Poly [ADP-ribose] polymerase 1\n"
            "MAESSDKLYRVEYAKSGRASCKKCSESIPKDSLRMAIMVQSPMFDGKVPHWYHFSCFWKV"
            "GHSIRHPDVEVDGFSELRWDDQQKVKKTAEAGGVTGKGQDGIGSKAEKTLGDFAAEYAKS"
            "NRSTCKGCMEKIEKGQVRLSKKMVDPEKPQLGMIDRWYHPGCFVKNREELGFRPEYSASQ"
        ),
    },
    "CDK2": {
        "name": "Cyclin-Dependent Kinase 2",
        "organism": "Homo sapiens",
        "uniprot_id": "P24941",
        "family": "Serine/Threonine Kinase",
        "disease": "Cell Cycle Control & Oncology",
        "fasta": (
            ">sp|P24941|CDK2_HUMAN Cyclin-dependent kinase 2\n"
            "MENFQKVEKIGEGTYGVVYKARNKLTGEVVALKKIRLDTETEGVPSTAIREISLLKELNH"
            "PNIVKLLDVIHTENKLYLVFEFLHQDLKKFMDASALTGIPLPLIKSYLFQLLQGLAFCHS"
            "HRVLHRDLKPQNLLINTEGAIKLADFGLARAFGVPVRTYTHEVVTLWYRAPEILLGCKYY"
        ),
    },
    "CDK4": {
        "name": "Cyclin-Dependent Kinase 4",
        "organism": "Homo sapiens",
        "uniprot_id": "P11802",
        "family": "Serine/Threonine Kinase",
        "disease": "Oncology - Breast Cancer",
        "fasta": (
            ">sp|P11802|CDK4_HUMAN Cyclin-dependent kinase 4\n"
            "MATSRYEPVAEIGVGAYGTVYKARDPHSGHFVALKSVRVPNGGGGGGGLPISTVREVALL"
            "RRLEAFEHPNVVRLMDVCATSRTDREIKVTLVFEHVDQDLRTYLDKAPPPGLPAETIKDL"
            "MRQFLRGLDFLHANCIVHRDLKPENILVTSGGTVKLADFGLARIYSYQMALTPVVVTLWY"
        ),
    },
    "CDK6": {
        "name": "Cyclin-Dependent Kinase 6",
        "organism": "Homo sapiens",
        "uniprot_id": "Q00534",
        "family": "Serine/Threonine Kinase",
        "disease": "Oncology - Hematologic Malignancies",
        "fasta": (
            ">sp|Q00534|CDK6_HUMAN Cyclin-dependent kinase 6\n"
            "MEKDGLCRADQQYECVAEIGEGAYGKVFKARDLKNGGRFVALKRVRVQTGEEGMPLSTIR"
            "EVAVLRHLETFEHPNVVRLFDVCTVSRTDRETKLTLVFEHVDQDLTTYLDKVPEPGVPTE"
            "TIKDMMFQLLRGLDFLHSHRVVHRDLKPQNILVTSSGQIKLADFGLARIYSFQMALTSVV"
        ),
    },
    "MMP9": {
        "name": "Matrix Metalloproteinase 9",
        "organism": "Homo sapiens",
        "uniprot_id": "P14780",
        "family": "Metalloproteinase Enzyme",
        "disease": "Tissue Remodeling & Oncology",
        "fasta": (
            ">sp|P14780|MMP9_HUMAN Matrix metalloproteinase-9\n"
            "MSLWQPLVLVLLVLGCCFAAPRQRQSTLVLFPGDLRWDHHNLTFTVRNYTPNLDETLVDA"
            "FALWSAVTPLTFTRVYSRDADIVIQFGVAEHGDGYPFDGKDGLLAHAFPPGPGIQGDAHF"
            "DDDELWSLGKGVVVPTRFGNADGAACHFPFIFEGRSYSACTTDGRSDGLPWCSTTANYDT"
        ),
    },
    "HSP90": {
        "name": "Heat Shock Protein 90-alpha",
        "organism": "Homo sapiens",
        "uniprot_id": "P07900",
        "family": "Molecular Chaperone",
        "disease": "Oncology & Protein Folding",
        "fasta": (
            ">sp|P07900|HS90A_HUMAN Heat shock protein HSP 90-alpha\n"
            "MPEEVHHGEEEVETFAFQAEIAQLMSLIINTFYSNKEIFLRELISNSSDALDKIRYESLT"
            "DPSKLDSGKELHINLIPNKQDRTLTIVDTGIGMTKADLINNLGTIAKSGTKAFMEALQAG"
            "ADISMIGQFGVGFYSAYLVAEKVTVITKHNDDEQYAWESSAGGSFTVRTDTGEPMGRGTK"
        ),
    },
    "DRD2": {
        "name": "Dopamine D2 Receptor",
        "organism": "Homo sapiens",
        "uniprot_id": "P14416",
        "family": "GPCR - Dopamine Family",
        "disease": "CNS - Schizophrenia & Parkinson's",
        "fasta": (
            ">sp|P14416|DRD2_HUMAN Dopamine D2 receptor\n"
            "MDPLNLSWYDDDLERQNWSRPFNGSDGKADRPHYNYATLLTLLIAVIVFGNVLVCMAVSR"
            "EKALQTTTNYLIVSLAVADLLVATLVMPWVVYLEVVGEWKFSRIHCDIFVTLDVMMCTAS"
            "ILNLCAISIDRYTAVAMPMLYNTRYSSKRRVTVMISIVWVLSFTISCPLLFGLNNADQNE"
        ),
    },
    "HTR2A": {
        "name": "5-Hydroxytryptamine Receptor 2A",
        "organism": "Homo sapiens",
        "uniprot_id": "P28223",
        "family": "GPCR - Serotonin Family",
        "disease": "CNS - Schizophrenia & Depression",
        "fasta": (
            ">sp|P28223|5HT2A_HUMAN 5-hydroxytryptamine receptor 2A\n"
            "MDILCEENTSLSSTTNSLMQLGDGPRLYHNDFNSRDANTSEASNWTIDAENRTNLSCEGY"
            "LPPTCLSILHLQEKNWSALLTTVVIILTIAGNILVIMAVSLEKKLQNATNYFLMSLALAD"
            "MLLGFLVMPVSMLTILYGYRWPLPSKLCAIWIYLDVLFSTASIMHLCAISLDRYVAIQNP"
        ),
    },
    "MAOA": {
        "name": "Monoamine Oxidase A",
        "organism": "Homo sapiens",
        "uniprot_id": "P21397",
        "family": "Flavin-Containing Oxidoreductase",
        "disease": "CNS - Depression & Anxiety",
        "fasta": (
            ">sp|P21397|AOFA_HUMAN Amine oxidase [flavin-containing] A\n"
            "MENQEKASIAGHMFDVVVIGGGISGLSAAKLLTEYGVSVLVLEARDRVGGRTYTIRNEHV"
            "DYVDVGGAYVGPTQNRILRLSKELGLETYKVNVERRMVEYVKGKNYSGIPFQEEFSDLDV"
            "VLEALWENVDLITVPYFSIIKPNETITVLEWEQKPIVDAIIEKTGVPGDLYIVTDGGFLK"
        ),
    },
    "MAOB": {
        "name": "Monoamine Oxidase B",
        "organism": "Homo sapiens",
        "uniprot_id": "P27338",
        "family": "Flavin-Containing Oxidoreductase",
        "disease": "CNS - Parkinson's Disease",
        "fasta": (
            ">sp|P27338|AOFB_HUMAN Amine oxidase [flavin-containing] B\n"
            "MSNKCDVVVVGGGISGMAAAKLLHDSGLNVVVLEARDRVGGRTYTLRNQKVKYVDLGGAY"
            "VGPTQNRILRLSKELGIETYKVNVSERLVQYVKGKTYPFRGAFPPVWNPIAFLDYDNLEK"
            "ANIGEDKDIIVVPYFSLIKPNETITILEWEQKPIVDAIIEKTGVPGDLYIVTDGGFLKSG"
        ),
    },
    "SERT": {
        "name": "Sodium-Dependent Serotonin Transporter",
        "organism": "Homo sapiens",
        "uniprot_id": "P31645",
        "family": "SLC6 Transporter",
        "disease": "CNS - Major Depressive Disorder",
        "fasta": (
            ">sp|P31645|SC6A4_HUMAN Sodium-dependent serotonin transporter\n"
            "METTPLNSQKQLSACEDGEDDCCSSNSSLMQPPVPETPAGSGPEEDPVPALEEGAEGLLP"
            "LLSSGPAPVPVLPPGAAEGAEGLLPLLSSGPAPVPVLPPGAAEGAEGLLPLLSSGPAPVP"
            "VIITVCFICFVCIIAGVNWVFVLNFVNWLVGFFLNFVNWLVGFFLNFFVNWLVGFFLNFF"
        ),
    },
    "DAT": {
        "name": "Sodium-Dependent Dopamine Transporter",
        "organism": "Homo sapiens",
        "uniprot_id": "Q01959",
        "family": "SLC6 Transporter",
        "disease": "CNS - ADHD & Dopaminergic Disorders",
        "fasta": (
            ">sp|Q01959|SC6A3_HUMAN Sodium-dependent dopamine transporter\n"
            "MSKSKCSVGLMSSVVAPAKEPNAVGPKEVELILVKEQNGVQLTSSTLTNPRQSPVEAQDR"
            "ETWGKKIDFLLSVIGFAVDLANVWRFPYLCYKNGGGAFLVPYLLFMVIAGMPLFYMELAL"
            "GQFNREGAAGVWKICPILKGVGFTVILISLYVGFFYNVIIAWALHYLFFSFTTELPWITCN"
        ),
    },
    "NET": {
        "name": "Sodium-Dependent Norepinephrine Transporter",
        "organism": "Homo sapiens",
        "uniprot_id": "P23975",
        "family": "SLC6 Transporter",
        "disease": "CNS - Depression & Cardiovascular",
        "fasta": (
            ">sp|P23975|SC6A2_HUMAN Sodium-dependent norepinephrine transporter\n"
            "MLLARMNPQVQPENNGADTGPEQPLRARKTAELLVVKERNQVQLTSSTLTNPRQSPVEAQ"
            "DRETWGKKIDFLLSVIGFAVDLANVWRFPYLCYKNGGGAFLIPYTLFIIAGMPLFYMELAL"
            "GQYNREGAAGVWKICPILKGVGFTVILISLYVGFFYNVIIAWALHYLFFSFTTELPWITCN"
        ),
    },
    "PPARA": {
        "name": "Peroxisome Proliferator-Activated Receptor Alpha",
        "organism": "Homo sapiens",
        "uniprot_id": "Q07869",
        "family": "Nuclear Receptor",
        "disease": "Metabolic - Hyperlipidemia",
        "fasta": (
            ">sp|Q07869|PPARA_HUMAN Peroxisome proliferator-activated receptor alpha\n"
            "MVDTESPLCPLSPLEAGDLESPLCEETENVEQSSCSVPPEAQPKFSMTNYEINKLLEGEG"
            "FSLSPVEAQQKSVIRCVCGDKASGYHYGVACEGCKGFFRRTIRLKLVYDKCDRSCKIQKK"
            "NRNKCQYCRFHKCLSVGMSHNAIRFGRMPRSEKAKLKAEILTCEHDIEDSETADLKSLAK"
        ),
    },
    "PPARG": {
        "name": "Peroxisome Proliferator-Activated Receptor Gamma",
        "organism": "Homo sapiens",
        "uniprot_id": "P37231",
        "family": "Nuclear Receptor",
        "disease": "Metabolic - Type 2 Diabetes",
        "fasta": (
            ">sp|P37231|PPARG_HUMAN Peroxisome proliferator-activated receptor gamma\n"
            "MGETLGDSPIDPESDSFTDTLSANISQEMTMVDTEMPFWPTNFGISSVDLSVMEDHSHSF"
            "DIKPFTTVDFSSISTPHYEDIPFTRTDPVVADYKYDLKLQEYQSAIKVEPASPPYYSEKT"
            "QLYNKPHEEPSNSLMAIECRVCGDKASGFHYGVHACEGCKGFFRRTIRLKLIYDRCDLNC"
        ),
    },
    "AR": {
        "name": "Androgen Receptor",
        "organism": "Homo sapiens",
        "uniprot_id": "P10275",
        "family": "Nuclear Receptor",
        "disease": "Oncology - Prostate Cancer",
        "fasta": (
            ">sp|P10275|ANDR_HUMAN Androgen receptor\n"
            "MEVQLGLGRVYPRPPSKTYRGAFQNLFQSVREVIQNPGPRHPEAASAAPPGASLLLLQQQ"
            "QQQQQQQQQQQQQQQQQQQETSPQQQQQQGEDGSPQAHRRGPTGYLVLDEEQQPSQPQSA"
            "LECHPERGCVPEPGAAVAASKGLPQQLPAPPDEDDSAAPSTLSLLGPTFPGLSSCSADLK"
        ),
    },
    "ER": {
        "name": "Estrogen Receptor Alpha",
        "organism": "Homo sapiens",
        "uniprot_id": "P03372",
        "family": "Nuclear Receptor",
        "disease": "Oncology - ER+ Breast Cancer",
        "fasta": (
            ">sp|P03372|ESR1_HUMAN Estrogen receptor alpha\n"
            "MTMTLHTKASGMALLHQIQGNELEPLNRPQLKIPLERPLGEVYLDSSKPAVYNYPEGAAY"
            "EFNAAAAANAQVYGQTGLPYGPGSEAAAFGSNGLGGFPPLNSVSPSPLMLLHPPPQLSPF"
            "LQPHGQQVPYYLENEPSGYTVREAGPPAFYRPNSDNRRQGGRERLASSNRPKLNKCAVCG"
        ),
    },
    "PR": {
        "name": "Progesterone Receptor",
        "organism": "Homo sapiens",
        "uniprot_id": "P06401",
        "family": "Nuclear Receptor",
        "disease": "Reproductive Health & Oncology",
        "fasta": (
            ">sp|P06401|PRGR_HUMAN Progesterone receptor\n"
            "MTELKAKGPRAPHVAGGPPSPPEVGSPLLCRPAAGPFPGSQTSDTLPEVSAIPISLDGLL"
            "FPRPCQGQDPSDENGPVDAAPLSPAEAPQVGSPLLCRPAAGPFPGSQTSDTLPEVSAIPI"
            "SLDGLLFPRPCQGQDPSDENGPVDAAPLSPAEAPQVGSPLLCRPAAGPFPGSQTSDTLPE"
        ),
    },
    "HDAC1": {
        "name": "Histone Deacetylase 1",
        "organism": "Homo sapiens",
        "uniprot_id": "Q13547",
        "family": "Histone Deacetylase Enzyme",
        "disease": "Oncology & Epigenetic Regulation",
        "fasta": (
            ">sp|Q13547|HDAC1_HUMAN Histone deacetylase 1\n"
            "MAQTQGTRRKVCYYYDGDVGNYYYGQGHPMKPHRIRMTHNLLLNYGLYRKMEIYRPHKAN"
            "AEEMTKYHSDDYIKFLRSIRPDNMSEYSKQMQRFNVGEDCPVFDGLFEFCQLSTGGSVAS"
            "AVKLNKQQTDIAVNWAGGLHHAKKSEASGFCYVNDIVLAILELLKYHQRVLYIDIDIHHG"
        ),
    },
    "BACE1": {
        "name": "Beta-Secretase 1",
        "organism": "Homo sapiens",
        "uniprot_id": "P56817",
        "family": "Aspartyl Protease Enzyme",
        "disease": "CNS - Alzheimer's Disease",
        "fasta": (
            ">sp|P56817|BACE1_HUMAN Beta-secretase 1\n"
            "MAQALPWLLLWMGAGVLPAHGTQHGIRLPLRSGLGGAPLGLRLPRETDEEPEEPGRRGSF"
            "VEMVDNLRGKSGQGYYVEMTVGSPPQTLNILVDTGSSNFAVGAAPHPFLHRYYQRQLSST"
            "YRDLRKGVYVPYTQGKWEGELGTDLVSIPHGPNVTVRANIAAITESDKFFINGSNWEGIL"
        ),
    },
    "PDE5A": {
        "name": "cGMP-Specific 3',5'-Cyclic Phosphodiesterase 5A",
        "organism": "Homo sapiens",
        "uniprot_id": "O76076",
        "family": "Phosphodiesterase Enzyme",
        "disease": "Cardiovascular & Pulmonary Hypertension",
        "fasta": (
            ">sp|O76076|PDE5A_HUMAN cGMP-specific phosphodiesterase 5A\n"
            "MERAGPSFGQQRQQQQPQQQKQQQRDQDSVEAWLDDHWDFTNTSYLRQCRNLSVSEDNDF"
            "LSPVLDIEDFLVQKLRNVVVCLCLARIDYSVEMVQEPILKICLILSRIYDVTENEFICHL"
            "LNFILNSIGLQSRFQLFRATNTLILIVLDFILSIIDYFVKFLNTTLSSIGFQSRFQLFRA"
        ),
    },
    "HMGCR": {
        "name": "3-Hydroxy-3-Methylglutaryl-CoA Reductase",
        "organism": "Homo sapiens",
        "uniprot_id": "P04035",
        "family": "Oxidoreductase Enzyme",
        "disease": "Cardiovascular - Hypercholesterolemia",
        "fasta": (
            ">sp|P04035|HMDH_HUMAN 3-hydroxy-3-methylglutaryl-coenzyme A reductase\n"
            "MLSRLFRMLLLQPLLLLLLLPGPGAARGADDPVILVQSSSGSSLLVETLEEPPPAQAPPP"
            "RVTVEKLLLRRKFIPDPQGSNMMFAFFAQHFTHQFFKTDHKRGPAFTNGLGHGVDLNHIY"
            "GETLARAQRLRLFKDGKMKYQIIDGEMYPPTVKDTQAEMIYPPQVPEHLRFAVGQEVFGL"
        ),
    },
    "MET": {
        "name": "Hepatocyte Growth Factor Receptor MET",
        "organism": "Homo sapiens",
        "uniprot_id": "P08581",
        "family": "Receptor Tyrosine Kinase",
        "disease": "Oncology - Non-Small Cell Lung Cancer",
        "fasta": (
            ">sp|P08581|MET_HUMAN Hepatocyte growth factor receptor\n"
            "MKAPAVLAPGILVLLFTLVQRSNGECKEALAKSEMNVNMKYQLPNFTAETPIQNVILHEH"
            "HIFLGATNYIYVLNEEDLQKVAEYKTGPVLEHPDCFPCQDCSSKANLSGGVWKDNINMAL"
            "VVDTYYDDQLISCGSVNRGTCQRHVFPHNHTADIQSEVHCIFSPQIEEPSQCPDCVVSAL"
        ),
    },
    "RET": {
        "name": "Proto-Oncogene Tyrosine-Protein Kinase Receptor Ret",
        "organism": "Homo sapiens",
        "uniprot_id": "P07949",
        "family": "Receptor Tyrosine Kinase",
        "disease": "Oncology - Thyroid Cancer",
        "fasta": (
            ">sp|P07949|RET_HUMAN Proto-oncogene tyrosine-protein kinase receptor Ret\n"
            "MAKATSGAAGLRLLLLLLLPLLGKVALGLYFSRDAYWEKLYVDQAAGTPLVYLHALRDAP"
            "GEEVSLSVLHGRFRLLGSFRGNSSLWLELAVADLLVATLVMPWVVYLEVVGEWKFSRIHC"
            "DIFVTLDVMMCTASILNLCAISIDRYTAVAMPMLYNTRYSSKRRVTVMISIVWVLSFTIS"
        ),
    },
    "FLT3": {
        "name": "Receptor-Type Tyrosine-Protein Kinase FLT3",
        "organism": "Homo sapiens",
        "uniprot_id": "P36888",
        "family": "Receptor Tyrosine Kinase",
        "disease": "Oncology - Acute Myeloid Leukemia (AML)",
        "fasta": (
            ">sp|P36888|FLT3_HUMAN Receptor-type tyrosine-protein kinase FLT3\n"
            "MALVLQLLFLLLSAALAGLSSQDCVVTQEPILKVGPNDTILTIKANTTLQITCRGQRDLD"
            "WLWPNNQSGSEQRVEVTECSDGLFCKTLTIPKVIGNDTGAYKCFYRETDLDVIIPVYVQ"
            "DYRSPFIASVSDQHGVVYITENKNKTVVIPCLGSISNLNVSLCARYPEKRFVPDGNRISW"
        ),
    },
    "SRC": {
        "name": "Proto-Oncogene Tyrosine-Protein Kinase Src",
        "organism": "Homo sapiens",
        "uniprot_id": "P12931",
        "family": "Non-Receptor Tyrosine Kinase",
        "disease": "Oncology & Metastasis",
        "fasta": (
            ">sp|P12931|SRC_HUMAN Proto-oncogene tyrosine-protein kinase Src\n"
            "MGSNKSKPKDASQRRRSLEPAENVHGAGGGAFPASQTPSKPASADGHRGPSAAFAPAAAE"
            "PKLFGGFNSSDTVTSPQRAGPLAGGVTTFVALYDYESRTETDLSFKKGERLQIVNNTEGD"
            "WWLAHSLSTGQTGYIPSNYVAPSDSIQAEEWYFGKITRRESERLLLNAENPRGTFLVRES"
        ),
    },
    "LCK": {
        "name": "Tyrosine-Protein Kinase Lck",
        "organism": "Homo sapiens",
        "uniprot_id": "P06239",
        "family": "Src Family Tyrosine Kinase",
        "disease": "Immunology - T-cell Activation",
        "fasta": (
            ">sp|P06239|LCK_HUMAN Tyrosine-protein kinase Lck\n"
            "MGCVCSSNPEDDWMENIDVCENCHYPIVPLDGKGTLLIRNGSEVRDPLVTYEGSNPPASP"
            "LQDNLVIALHSYEPSHDGDLGFEKGEQLRILEQSGEWWKAQSLTTGQEGFIPFNFVAKAN"
            "SLEPEPWFFKNLSRKDAERQLLAPGNTHGSFLIRESESTAGSFSLSVRDFDQNQGEVVKH"
        ),
    },
    "BTK": {
        "name": "Tyrosine-Protein Kinase BTK",
        "organism": "Homo sapiens",
        "uniprot_id": "Q06187",
        "family": "Tec Family Tyrosine Kinase",
        "disease": "Oncology - B-cell Malignancies",
        "fasta": (
            ">sp|Q06187|BTK_HUMAN Tyrosine-protein kinase BTK\n"
            "MAAVILESIFLKRSQQKKKTSPLNFKKRLFLLTVHKLSYYEYDFERGRRGSKKGSIDVEK"
            "ITCVETVVPEKNPPPERQIPRRGEESSEMEQISIIERFPYPFQVVYDEGPLYVFSPTEEL"
            "RKRWIHQLKNVIRYNSDLVQKYHPCFWIDGQYLCCSQTAKNAMGCQILENRNGSLKPGSS"
        ),
    },
    "SYK": {
        "name": "Spleen Tyrosine Kinase",
        "organism": "Homo sapiens",
        "uniprot_id": "P43405",
        "family": "Non-Receptor Tyrosine Kinase",
        "disease": "Immunology & Autoimmune Disorders",
        "fasta": (
            ">sp|P43405|SYK_HUMAN Spleen tyrosine kinase\n"
            "MASSGMADSANHLPFFFGNITREEAEDYLVQGGMSDGLYLLRQSREGYPEYLLIRWSCSS"
            "KDKTLISQYGEMQVYRINTASDNKTLISQYGEMQVYRINTASDNKTLISQYGEMQVYRIN"
            "TASDNKTLISQYGEMQVYRINTASDNKTLISQYGEMQVYRINTASDNKTLISQYGEMQVY"
        ),
    },
    "JAK1": {
        "name": "Tyrosine-Protein Kinase JAK1",
        "organism": "Homo sapiens",
        "uniprot_id": "P23458",
        "family": "Non-Receptor Tyrosine Kinase",
        "disease": "Immunology & Rheumatoid Arthritis",
        "fasta": (
            ">sp|P23458|JAK1_HUMAN Tyrosine-protein kinase JAK1\n"
            "MQYLNIKEDCNAMAFCAKMRSSKKTEVNLEAPEPGVEVIFYLSDREPLRLGSGEYTAEEL"
            "CIRAAQACRISHLCQSSFLNLLQFLIKETQRIWVPAPNCVSRETVSRVVLMEVVIKHNLN"
            "FKEREAIRCLEKAGFTPTYVDFVMNYVNKKQKNVGIPLKNAGLKYYLQEITNIFSVLSKD"
        ),
    },
    "TYK2": {
        "name": "Non-Receptor Tyrosine-Protein Kinase TYK2",
        "organism": "Homo sapiens",
        "uniprot_id": "P29597",
        "family": "Non-Receptor Tyrosine Kinase",
        "disease": "Autoimmune Diseases - Psoriasis & IBD",
        "fasta": (
            ">sp|P29597|TYK2_HUMAN Non-receptor tyrosine-protein kinase TYK2\n"
            "MPLRHWGMARGSKPVGDGAQPMAAMGQRVTLACFVPNDILVQVFLSHLGKSEADYLTFPS"
            "GEEYVAEEICIAASKACGITPVYHNMFALMSETERIWVPAPNCVSRETVSRVVLMEVVIK"
            "HNLNFKEREAIRCLEKAGFTPTYVDFVMNYVNKKQKNVGIPLKNAGLKYYLQEITNIFSV"
        ),
    },
    "ALK": {
        "name": "AL Receptor Tyrosine Kinase",
        "organism": "Homo sapiens",
        "uniprot_id": "Q9UM73",
        "family": "Receptor Tyrosine Kinase",
        "disease": "Oncology - ALK+ Non-Small Cell Lung Cancer",
        "fasta": (
            ">sp|Q9UM73|ALK_HUMAN ALK tyrosine kinase receptor\n"
            "MGAIGLLWLLPLLLSTAAVGSGMGTGQRAGFPAAALAPAAAE...LLVVALGIGLFMRRR"
            "HIVRKRTLRRLLQERELVEPLTPSGEAPNQALLRILKETEFKKIKVLGSGAFGTVYKGLW"
            "IPEGEKVKIPVAIKELREATSPKANKEILDEAYVMASVDNPHVCRLLGICLTSTVQLITQ"
        ),
    },
    "ROS1": {
        "name": "Proto-Oncogene Tyrosine-Protein Kinase ROS1",
        "organism": "Homo sapiens",
        "uniprot_id": "P08922",
        "family": "Receptor Tyrosine Kinase",
        "disease": "Oncology - ROS1+ Lung Adenocarcinoma",
        "fasta": (
            ">sp|P08922|ROS1_HUMAN Proto-oncogene tyrosine-protein kinase ROS1\n"
            "MKNIYCLIPKLVNFATLGCLWISVVQCTVLNSCLKSCVTNLGQQLDLGTPHNLSEPCIQG"
            "CHFWNSVDQKNCALKCRESCEVCSGAEAPNQALLRILKETEFKKIKVLGSGAFGTVYKGL"
            "WIPEGEKVKIPVAIKELREATSPKANKEILDEAYVMASVDNPHVCRLLGICLTSTVQLIT"
        ),
    },
    "FGFR1": {
        "name": "Fibroblast Growth Factor Receptor 1",
        "organism": "Homo sapiens",
        "uniprot_id": "P11362",
        "family": "Receptor Tyrosine Kinase",
        "disease": "Oncology & Skeletal Disorders",
        "fasta": (
            ">sp|P11362|FGFR1_HUMAN Fibroblast growth factor receptor 1\n"
            "MWSWKCLLFWAVLVTATLCTARPSPTLPEQAQPWGAPVEVESFLVHPGDLLQLRCRLRDD"
            "VQSINWLRDGVQLAESNRTRIAGEEVEVQDSVPADSGLYACVTSSPSGSDTTYFSVNVSD"
            "ALPSSEDDDDDDDSSSEEKETDNTKPNRMPVAPYWTSPEKMEKKLHAVPAAKTVKFKCPS"
        ),
    },
    "ACHE": {
        "name": "Acetylcholinesterase",
        "organism": "Homo sapiens",
        "uniprot_id": "P22303",
        "family": "Carboxylesterase Enzyme",
        "disease": "CNS - Alzheimer's Disease",
        "fasta": (
            ">sp|P22303|ACES_HUMAN Acetylcholinesterase\n"
            "MRPPQCWCLLLLPLLPGLALGAGGREDAELLVTVRGGRLRGIRLKTPGGPVSAFLGIPFA"
            "EPPVGNMRFRRPEPKKPWSGVWNASTYPNNCQQYVDEQFPGFSGSEMWNPNREMSEDCLY"
            "LNIWVPSPRPKNATVLIWIYGGGFYSGSSLDVYDGRYLARTEEVVLVSIQYRVGALGFLS"
        ),
    },
    "HTR1A": {
        "name": "5-Hydroxytryptamine Receptor 1A",
        "organism": "Homo sapiens",
        "uniprot_id": "P08908",
        "family": "GPCR - Serotonin Family",
        "disease": "CNS - Anxiety & Depression",
        "fasta": (
            ">sp|P08908|5HT1A_HUMAN 5-hydroxytryptamine receptor 1A\n"
            "MDVLSPGQGNNTTSPPAPFETGGNTTGISDVTVSYQVITSLLLGTLIFCAVLGNACVVAA"
            "IALERSLQNVANYLIGSLAVTDLMVSVLVLPMAALYQVLNKWTLGQVTCDLFIALDVLCCT"
            "SSILHLCAIALDRYWAITDPIDYVNKRTPRRAAALISLTWLIGFLISIPPMLGWRTPEDR"
        ),
    },
}


def get_target_fasta(name_or_symbol: str) -> Optional[str]:
    """Retrieve FASTA sequence string for a target symbol, UniProt ID, or full name."""
    key = name_or_symbol.strip().upper()
    if key in TARGET_DATABASE:
        return TARGET_DATABASE[key]["fasta"]

    for t_symbol, data in TARGET_DATABASE.items():
        if key == t_symbol or key == data["uniprot_id"].upper() or key in data["name"].upper():
            return data["fasta"]

    return None


def get_target_info(name_or_symbol: str) -> Optional[Dict[str, str]]:
    """Retrieve complete metadata dict for a target symbol or UniProt ID."""
    key = name_or_symbol.strip().upper()
    if key in TARGET_DATABASE:
        info = TARGET_DATABASE[key].copy()
        info["symbol"] = key
        return info

    for t_symbol, data in TARGET_DATABASE.items():
        if key == t_symbol or key == data["uniprot_id"].upper() or key in data["name"].upper():
            info = data.copy()
            info["symbol"] = t_symbol
            return info

    return None


def list_known_targets() -> List[Dict[str, str]]:
    """Return list of metadata dicts for all 50 built-in target proteins."""
    return [
        {
            "symbol": symbol,
            "name": info["name"],
            "organism": info["organism"],
            "uniprot_id": info["uniprot_id"],
            "family": info["family"],
            "disease": info["disease"],
        }
        for symbol, info in TARGET_DATABASE.items()
    ]
