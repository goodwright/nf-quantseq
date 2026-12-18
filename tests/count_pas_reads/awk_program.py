"""Prints the awk program GENERATE_COUNT_TABLE gives BEDGRAPHCONVERT_AWK (the
Groovy string literal in subworkflows/local/generate_count_table.nf), so CI runs
the pipeline's own command on the module's count file."""
import os
import re

nf = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "subworkflows", "local", "generate_count_table.nf")
m = re.search(r"BEDGRAPHCONVERT_AWK\(\s*COUNT_PAS_READS\.out\.overlap,\s*(?://[^\n]*\n\s*)*'([^']*)'", open(nf).read())
print(m.group(1))
