# Collaborate With Others

1. Fork the clone one of the repositories you were assigned to review.
I am forking [Subodh Niroula's course repository] (https://github.com/niroulasubodh/bioinfo-2026).

2. Verify that the code is not doing something dangerous.
I asked VSCode: Can you verify that [this code] (https://github.com/cjpauly/niroulasubodh_bioinfo-2026/blob/main/week02/Makefile) is not dangerous?

The task was routed to MAI-Code-1.1-Flash, which:
   - Fetched https://raw.githubusercontent.com/cjpauly/niroulasubodh_bioinfo-2026/main/week02/Makefile
   - Ran terminal command:
```
curl -L --fail --silent https://raw.githubusercontent.com/cjpauly/niroulasubodh_bioinfo-2026/main/week02/Makefile | sed -n '1,220p'
```
   - Determined that "The Makefile is limited to fetching public NCBI genome files and indexing them"
   - Ran terminal command:
```
python - <<'PY'
import urllib.request
url='https://raw.githubusercontent.com/cjpauly/niroulasubodh_bioinfo-2026/main/week02/Makefile'
text=urllib.request.urlopen(url, timeout=20).read().decode('utf-8', 'replace')
for i,line in enumerate(text.splitlines(),1):
    if i<=220:
        print(f'{i:03}: {line}')
PY
Completed with input: python - <<'PY'
import urllib.request
url='https://raw.githubusercontent.com/cjpauly/niroulasubodh_bioinfo-2026/main/week02/Makefile'
text=urllib.request.urlopen(url, timeout=20).read().decode('utf-8', 'replace')
for i,line in enumerate(text.splitlines(),1):
    if i<=220:
        print(f'{i:03}: {line}')
PY
```
   - Assessed that the Makefile does not show typical malware behavior. It is a bioinformatics data-prep workflow:
     - downloads a specific NCBI genome archive from a fixed URL:
  `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/850/405/...`
     - decompresses it with `gunzip`
     - renames the output files into a local `datasets/` structure
     - indexes the FASTA with `samtools faidx`
     - sorts and compresses the GFF with `grep`, `sort`, `bgzip`, then indexes with `tabix`
     - removes only its own local output directory via `rm -rf $(DATASETS_DIR)`
   - Determined that none of the usual dangerous patterns were present:
     - no `curl ... | sh`
     - no `sudo`
     - no privilege escalation
     - no downloading from arbitrary or unknown hosts
     - no `chmod +x`
     - no commands that target system directories like `/etc`, `/bin`, `/usr`, or the user’s home
     - no script execution from the downloaded files
   - The only destructive action is:
     - `rm -rf $(DATASETS_DIR)`

     - That is not system-wide; it only removes a project-local folder named `datasets` in the current working directory.

In summary: "this is a normal research pipeline that fetches public genome data and prepares it locally. It is not behaving like a malicious payload."

3. Evaluate the README.md of the assignment.
I asked VSCode: Please evaluate [this README file] (https://github.com/cjpauly/niroulasubodh_bioinfo-2026/blob/main/week02/README.md)

The task was routed to MAI-Code-1.1-Flash, which determined this README:
   - Describes a project to visualize the Orthohantavirus Andes genome in IGV
   - Lists prerequisites: IGV installed locally
   - Explains the purpose of the dataset and biological context
   - Tells the user to run make to fetch and prepare FASTA/GFF data
   - Points users to generated files under a local datasets directory
   - Instructs them to open those files in IGV

4. Does the README.md make it clear how to run the code and what the outcomes are?
This README is very well-written; it tells users that they need to have IGV installed before running the Makefile, it reminds users that comments on the Makefile are important for installing other packages, and it tells users where to find relevant files.

5. Verify that the results are reproducible. Does the code do what the author says it does?
I downloaded and ran the Makefile, and it successfully output the correct files to `datasets/fasta/` and `datasets/gff`:
```
(bioinfo)
cjpauly@DESKTOP-7GB5OTF /mnt/c/Users/cjpau/Downloads/datasets
tree
.
├── fasta
│   ├── GCF_000850405.1_ViralMultiSegProj14746_genomic.fna.gz
│   ├── orthohantavirus_genomic.fna
│   └── orthohantavirus_genomic.fna.fai
└── gff
    ├── GCF_000850405.1_ViralMultiSegProj14746_genomic.gff.gz
    ├── orthohantavirus_genomic.gff
    ├── orthohantavirus_genomic.sorted.gff.gz
    └── orthohantavirus_genomic.sorted.gff.gz.tbi

3 directories, 7 files
```

6. Ask the AI Agent to compare your solution to theirs.

I asked VSCode: Compare these two Makefiles: https://github.com/cjpauly/niroulasubodh_bioinfo-2026/blob/main/week02/Makefile and https://github.com/cjpauly/appbio-2026/blob/main/week02/Makefile.

The task was routed to MAI-Code-1.1-Flash, which determined that the main differences is in style and emphasis:

![alt text](images/image.png)

7. Ask the AI Agent to evaluate which solution it thinks is better.

I asked VSCode: Which solution do you think is better?

The task was routed to MAI-Code-1.1-Flash, which determined my Makefile was better for a "class/project workflow," especially if the goal is "download data, index it, and use it quickly." It also determined that Subodh's Makefile was easier to adapt to new NCBI accessions and better for building a reusable pipeline.

8. In a paragraph or two, summarize your findings above.

Subodh's assignment is more robust to upstream changes like different accession numbers and preparing datasets in a reproducible manner, while mine is simpler and easier to use for small projects like in-class assignments.


9. Make a change to the forked repository that addresses an issue you found.
I asked VSCode: Modify this Makefile (https://github.com/cjpauly/niroulasubodh_bioinfo-2026/blob/main/week02/Makefile) so that it is more user-friendly and includes built-in IGV launching.

This task was routed to MAI-Code-1.1-Flash, which added:
   - `make help` to list available targets
   - a clearer default `make` target
   - `make stats` to show genome size and annotation count
   - `make index` to build both index files
   - `make igv` to launch the prepared FASTA/GFF in IGV, with a clear error if IGV is not installed


10. Commit and push the change to your fork.

Updated [the Makefile] (https://github.com/cjpauly/niroulasubodh_bioinfo-2026/blob/main/week02/Makefile).

11. On the GitHub interface create a pull request to the original repository.

[Pull request] (https://github.com/niroulasubodh/bioinfo-2026/pull/1) created.

12. The author will review the pull request and merge it if they agree with your changes.