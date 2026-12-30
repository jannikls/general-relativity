"""Cross-check the analytic input to families.py with the supplied radial sums."""
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from families import radial, crossed, source, T, L
import closed
for l in range(2,17):
    assert T(l)==closed.T(l)
    assert source(l)==closed.sig(2,l)
    for j in [l,l+2]:
        for rank in ([0,2,4] if j==l else [2,4]):
            fn=lambda x:closed.s_channel(2,2,l,j,x,rank)
            q=closed.reg(fn,rank,closed.nrange(2,2,rank))
            assert q==radial(l,j,rank),(l,j,rank,q,radial(l,j,rank))
        for rank in range(max(l-2,j-2),l+3,2):
            assert crossed(l,j,rank)==closed.t_channel(2,l,2,j,rank)
    print(l,'Reduced direct and crossed kernels agree')
