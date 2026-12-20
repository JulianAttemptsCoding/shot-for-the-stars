"""Emit RLE witnesses for the clocked AND and NAND constructions."""
from itertools import product
from kinetics import A, shift, transform
from witness import emit

CLOCK = 80
PAD = 16
WORDS = ('11','10','01','00','11')
SQUARES = frozenset((x,y) for x in [15,16] for y in [-2,-1,11,12])

def data(word,t,nand):
    a = A(t)
    b = shift(transform(a,4),(0,10))
    r = shift(transform(A(t+3),1),(17,-10))
    return (a if word[0]=='1' else frozenset()) | (b if word[1]=='1' else frozenset()) | (r if nand else frozenset())

def seed(words,nand,t=-PAD):
    return SQUARES.union(*(data(bits,t-i*CLOCK,nand) for i,bits in enumerate(words)))

if __name__=='__main__':
    for gate in ('and','nand'):
        nand = gate=='nand'
        for bits in ('00','01','10','11'):
            emit(gate+'-'+bits,seed([bits],nand),gate.upper()+' '+bits,
                 'Read after tick 78. A pulse is 1 and no pulse is 0.')
        emit(gate+'-stream',seed(WORDS,nand),gate.upper()+' pulse train',
             'Inputs 11,10,01,00,11. Slots begin at 16,96,176,256,336. Read each 62 ticks later.')
