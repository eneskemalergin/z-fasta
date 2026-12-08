# The files every feature draws its inputs from, sourced by bench.sh, with one
# short description each. bench/lib/corpus/make.sh and bench/lib/shapes/make.sh
# build them.
REAL_SOURCES=human-genome,human-transcripts,human-proteome,swissprot
# Each sweep moves one thing: the size of the file with 100 records in it, and
# the number of records in 100 MiB.
SIZE_SWEEP=size-1m,size-10m,size-100m,size-1g
RECORD_SWEEP=size-100m,records-1k,records-10k,records-100k,records-1m

describe human-genome "Human genome"
describe human-transcripts "Human transcripts"
describe human-proteome "Human proteome"
describe swissprot "Swiss-Prot"
describe size-1m "1 MiB"
describe size-10m "10 MiB"
describe size-100m "100 MiB"
describe size-1g "1 GiB"
describe records-1k "1,000 records"
describe records-10k "10,000 records"
describe records-100k "100,000 records"
describe records-1m "1,000,000 records"
describe uneven "100,000 records, uneven lines"
