"""Expected binary64 bit patterns, independent of the tested NumPy arithmetic."""
EXPECTED={
    1:(0,0),
    39:(0,0),
    40:(1,2),
    0x8000000000000000:(0,0),
    0x3fa0000000000000:(0x3f3999999999999a,0x3f4999999999999a),
}

def check_words(word,j,p,out):
    if j not in (300,800) or word not in EXPECTED:raise ValueError('case')
    for stage,lines,want in zip(('momentum','outgoing'),(p,out),EXPECTED[word]):
        if len(lines)!=2 or any(len(line)!=802 for line in lines):raise ValueError(stage+' layout')
        for f,line in enumerate(lines):
            for i,bits in enumerate(line):
                expected=want if (f,i)==(1,j) else 0
                if int(bits)!=expected:
                    raise AssertionError((stage,f,i,hex(int(bits)),hex(expected)))
