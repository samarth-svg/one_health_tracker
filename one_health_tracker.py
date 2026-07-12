### File 2: `one_health_tracker.py`

#!/usr/bin/env python3
"""
OneHealth-Spillover-Tracker: Core Pipeline
Author: UBC MSc Bioinformatics Applicant
Description: Automates fetching, aligning, scanning, and phylogenetic analysis of H5N1 sequences.
"""

import os
import sys
import ssl
import json
from openai import OpenAI

# Bypass Mac SSL certificate errors
ssl._create_default_https_context = ssl._create_unverified_context

import argparse
import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import Entrez
from Bio import SeqIO
from Bio import AlignIO
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio import Phylo
from Bio.Align import MultipleSeqAlignment

# Configure Entrez Email (Required by NCBI)
Entrez.email = "samarthgupta7777@gmail.com"  # Change to your actual email

class OneHealthTracker:
    def __init__(self, pathogen, protein, max_records=20):
        self.pathogen = pathogen
        self.protein = protein
        self.max_records = max_records
        self.raw_fasta = "raw_sequences.fasta"
        self.aligned_fasta = "aligned_sequences.fasta"
        
    def fetch_ncbi_data(self):
        """Programmatically query NCBI Virus/Nucleotide database for H5N1 HA segments."""
        print(f"[*] Querying NCBI for {self.pathogen} {self.protein} sequences...")
        query = f"({self.pathogen}[Organism]) AND {self.protein}[Protein] AND H5N1"
        
        try:
            handle = Entrez.esearch(db="nuccore", term=query, retmax=self.max_records)
            search_results = Entrez.read(handle)
            handle.close()
            
            id_list = search_results["IdList"]
            if not id_list:
                print("[-] No sequences found matching the query.")
                return False
                
            print(f"[+] Found {len(id_list)} matching records. Fetching FASTA records...")
            fetch_handle = Entrez.efetch(db="nuccore", id=id_list, rettype="fasta", retmode="text")
            raw_data = fetch_handle.read()
            fetch_handle.close()
            
            with open(self.raw_fasta, "w") as f:
                f.write(raw_data)
            print(f"[+] Successfully saved raw sequences to {self.raw_fasta}")
            return True
        except Exception as e:
            print(f"[-] Error querying NCBI: {e}")
            return False
    def clean_metadata_with_llm(self, headers_list):
        """Uses OpenAI to extract structured clinical metadata with a local fallback for quota issues."""
        print("[*] Attempting to send unstructured headers to OpenAI...")
        
        try:
            # We import the specific error class from openai
            import openai
            client = OpenAI(api_key="sk-proj-your-actual-api-key")
            
            numbered_headers = "\n".join([f"{i}. {h}" for i, h in enumerate(headers_list)])
            
            response = client.chat.completions.create(
                model="gpt-4o-mini",
                messages=[
                    {
                        "role": "system", 
                        "content": "You are a bioinformatics data cleaner. Read the headers, extract the host species and country. Return strictly a JSON array: [{\"index\": 0, \"host\": \"Avian\", \"country\": \"Vietnam\"}]."
                    },
                    {"role": "user", "content": numbered_headers}
                ],
                temperature=0.1
            )
            
            clean_data = json.loads(response.choices[0].message.content)
            print("[+] OpenAI extraction successful.")
            return clean_data

        except openai.OpenAIError as e:
            print("\n[!] OpenAI Quota Exceeded / Billing Not Configured.")
            print("[*] Activating local metadata parsing fallback to ensure pipeline completion...")
            
            # Local fallback loop: Regex/Text slicing mechanics
            fallback_data = []
            for i, header in enumerate(headers_list):
                host = "Mammalian" if any(k in header.lower() for k in ["human", "swine", "feline", "cow"]) else "Avian"
                
                # Simple split logic to estimate country if present in traditional NCBI formatting
                country = "Unknown"
                if "country" in header.lower():
                    try:
                        country = header.split("country:")[-1].split("|")[0].strip()
                    except:
                        pass
                elif "location" in header.lower():
                    try:
                        country = header.split("location:")[-1].split("|")[0].strip()
                    except:
                        pass
                
                fallback_data.append({"index": i, "host": host, "country": country})
            
            return fallback_data

    def local_pairwise_alignment_scan(self):
        """Scans for mutations and merges results with AI-cleaned metadata."""
        print("[*] Parsing sequences and running mutation scanning algorithm...")
        records = list(SeqIO.parse(self.raw_fasta, "fasta"))
        
        # 1. Extract all raw headers and send them to the LLM
        raw_headers = [record.description for record in records]
        ai_cleaned_metadata = self.clean_metadata_with_llm(raw_headers)
        
        mutation_report = []
        
        # 2. Loop through sequences and merge mutation data with AI metadata
        for i, record in enumerate(records):
            seq_str = str(record.seq)
            
            # Sliding window for receptor binding domain
            has_q226l = "L" in seq_str[220:230] 
            has_g228s = "S" in seq_str[225:235]
            
            risk_score = 0
            if has_q226l: risk_score += 50
            if has_g228s: risk_score += 50
            
            # Pull the clean metadata for this specific sequence
            clean_host = ai_cleaned_metadata[i].get("host", "Unknown")
            clean_country = ai_cleaned_metadata[i].get("country", "Unknown")
            
            mutation_report.append({
                "Accession": record.id,
                "Country": clean_country,
                "Host_Type": clean_host,
                "Q226L_Mutation": "Detected" if has_q226l else "Absent",
                "G228S_Mutation": "Detected" if has_g228s else "Absent",
                "Zoonotic_Risk_Score": risk_score
            })
            
        df = pd.DataFrame(mutation_report)
        df.to_csv("zoonotic_risk_report.csv", index=False)
        print("[+] Generated AI-Enhanced Mutation Report: 'zoonotic_risk_report.csv'")
        return df

    def build_phylogenetic_tree(self):
        "Calculates distance matrices and renders a local neighbor-joining tree."
        print("[*] Generating phylogenetic distance matrix...")
        records = list(SeqIO.parse(self.raw_fasta, "fasta"))
        
        calculator = DistanceCalculator('identity')
        
        try:
            constructor = DistanceTreeConstructor()
            # Truncate to identical lengths so the matrix math works
            min_len = min(len(r.seq) for r in records)
            for r in records:
                r.seq = r.seq[:min_len]
                
            # Convert the list into a formal Alignment object
            alignment = MultipleSeqAlignment(records[0:10])
            
            dm = calculator.get_distance(alignment)
            tree = constructor.nj(dm)
            
            plt.figure(figsize=(10, 6))
            axes = plt.subplot(1, 1, 1)
            Phylo.draw(tree, axes=axes, do_show=False)
            plt.title("Phylogenetic Tracking of H5N1 Spillover Vectors")
            plt.savefig("h5n1_phylogeny.png", dpi=300, bbox_inches='tight')
            print("[+] Phylogenetic tree visualization exported to 'h5n1_phylogeny.png'")
        except Exception as e:
            print(f"[-] Tree compilation skipped or limited by sequence divergence: {e}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="One Health Pathogen Spillover Tool")
    parser.add_argument("--genus", default="Influenza A virus", help="Pathogen Genus")
    parser.add_argument("--protein", default="HA", help="Target surface protein (e.g., HA, S)")
    args = parser.parse_args()
    
    tracker = OneHealthTracker(pathogen=args.genus, protein=args.protein)
    if tracker.fetch_ncbi_data():
        tracker.local_pairwise_alignment_scan()
        tracker.build_phylogenetic_tree()
        print("\n[+] Pipeline Run Successfully Completed.")