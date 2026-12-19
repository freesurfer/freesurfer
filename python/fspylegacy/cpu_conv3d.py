"""Bound the memory of PyTorch 3D convolutions on CPUs without oneDNN.

PyTorch builds without oneDNN (mkldnn), such as the macOS arm64 wheels, compute CPU 3D
convolutions with `slow_conv3d`, which first unfolds the whole input into a vol2col
buffer of batch x kd*kh*kw x in_channels x output voxels x 4 bytes: about 29 GB for a
3x3x3 convolution with 16 channels at 256^3, and tens of GB for the 64-channel UNets
of several FreeSurfer tools. Computing the convolution in slabs along the depth axis,
each with the input rows its receptive field needs, gives the same values while
capping that buffer at about `max_bytes`.

Call `limit_cpu_conv3d_memory()` once, before building or running the model. It
replaces `torch.nn.functional.conv3d` (also used by `torch.nn.Conv3d`) and
`torch.conv3d` with a wrapper that only changes the computation for CPU inputs when
oneDNN is unavailable or disabled, and only when the buffer would exceed `max_bytes`.
Everywhere else (GPUs, x86 builds with oneDNN) the original function runs unchanged.
"""

import torch
import torch.nn.functional as F

# The installed wrapper keeps the function it replaced in this attribute, so a reload of
# this module, or another copy of it, finds the real conv3d instead of the wrapper.
_ORIGINAL_ATTR = '_cpu_conv3d_original'
_original_conv3d = getattr(torch.conv3d, _ORIGINAL_ATTR, None)
_DEFAULT_MAX_BYTES = 2**30
_max_bytes = _DEFAULT_MAX_BYTES


def _triple(v):
    """(v, v, v) for an int or a sequence of 1, the sequence for 3, None otherwise (as
    PyTorch, which raises for any other length)."""
    if isinstance(v, (tuple, list)):
        if len(v) == 3:
            return tuple(int(i) for i in v)
        return (int(v[0]),) * 3 if len(v) == 1 else None
    return (int(v),) * 3


def _onednn_active():
    return torch.backends.mkldnn.is_available() and torch.backends.mkldnn.enabled


def conv3d_slabs(input, weight, bias=None, stride=1, padding=0, dilation=1, groups=1,
                 max_bytes=None, conv=None):
    """Same as `torch.nn.functional.conv3d`, computed in depth slabs when the input is
    on a CPU without oneDNN and the vol2col buffer would exceed `max_bytes`."""
    conv = conv or _original_conv3d or torch.conv3d
    max_bytes = _max_bytes if max_bytes is None else max_bytes
    args = (input, weight, bias, stride, padding, dilation, groups)

    if (not isinstance(input, torch.Tensor) or input.dim() != 5 or input.device.type != 'cpu'
            or input.is_mkldnn or _onednn_active()):
        return conv(*args)
    n, c, d, h, w = input.shape
    k = tuple(weight.shape[2:])
    st = _triple(stride)
    dil = _triple(dilation)
    pad = None if isinstance(padding, str) else _triple(padding)
    if st is None or dil is None or (pad is None and not isinstance(padding, str)):
        return conv(*args)  # raises PyTorch's error
    # (before, after) zero padding per spatial axis
    if isinstance(padding, str):
        if padding == 'valid':
            pads = ((0, 0),) * 3
        elif padding == 'same' and st == (1, 1, 1):
            # as PyTorch: the extra row of an odd total goes after
            tot = [dl * (kk - 1) for dl, kk in zip(dil, k)]
            pads = tuple((t // 2, t - t // 2) for t in tot)
        else:
            return conv(*args)
    else:
        pads = tuple((p, p) for p in pad)

    (kd, kh, kw), (sd, sh, sw), (dd, dh, dw) = k, st, dil
    (pd0, pd1), (ph0, ph1), (pw0, pw1) = pads
    # slow_conv3d unfolds nothing for this case: it is a plain matrix product
    if (k == (1, 1, 1) and st == (1, 1, 1) and dil == (1, 1, 1) and groups == 1
            and pads == ((0, 0),) * 3):
        return conv(*args)
    od = (d + pd0 + pd1 - dd * (kd - 1) - 1) // sd + 1
    oh = (h + ph0 + ph1 - dh * (kh - 1) - 1) // sh + 1
    ow = (w + pw0 + pw1 - dw * (kw - 1) - 1) // sw + 1
    if od <= 1 or oh <= 0 or ow <= 0:
        return conv(*args)

    # vol2col bytes for one output depth plane: slow_conv3d unfolds the whole batch and
    # all input channels at once, whatever the groups
    plane = n * kd * kh * kw * c * oh * ow * input.element_size()
    if plane * od <= max_bytes:
        return conv(*args)
    step = max(1, int(max_bytes // plane))

    # in-plane padding: symmetric goes to the convolution, asymmetric is added to each slab
    sym = ph0 == ph1 and pw0 == pw1
    hw_pad = (ph0, pw0) if sym else (0, 0)
    grad = torch.is_grad_enabled() and any(
        t is not None and t.requires_grad for t in (input, weight, bias))
    out = None
    pieces = []
    for o0 in range(0, od, step):
        o1 = min(o0 + step, od)
        # input rows needed by output planes o0..o1-1, zero padding outside the volume
        i0 = o0 * sd - pd0
        i1 = (o1 - 1) * sd - pd0 + dd * (kd - 1) + 1
        # the window [i0, i1) can lie partly or wholly in the padding before 0 or after d
        lo = min(max(i0, 0), d)
        hi = max(min(i1, d), lo)
        before = min(max(-i0, 0), i1 - i0)
        after = min(max(i1 - d, 0), i1 - i0)
        xs = input[:, :, lo:hi]
        p = (0, 0, 0, 0) if sym else (pw0, pw1, ph0, ph1)
        if before or after or any(p):
            xs = F.pad(xs, p + (before, after))
        ys = conv(xs, weight, bias, (sd, sh, sw), (0,) + hw_pad, (dd, dh, dw), groups)
        if grad:
            pieces.append(ys)
            continue
        if out is None:
            out = ys.new_empty((ys.shape[0], ys.shape[1], od, ys.shape[3], ys.shape[4]))
        out[:, :, o0:o1] = ys
    return torch.cat(pieces, dim=2) if grad else out


def _wrapper(input, weight, bias=None, stride=1, padding=0, dilation=1, groups=1):
    return conv3d_slabs(input, weight, bias, stride, padding, dilation, groups)


def limit_cpu_conv3d_memory(max_bytes=None):
    """Route `torch.nn.functional.conv3d` and `torch.conv3d` through `conv3d_slabs` when
    PyTorch has no oneDNN (e.g. macOS arm64), capping their buffer at about `max_bytes`
    (None: 1 GiB). Returns True if the wrapper is installed."""
    global _original_conv3d, _max_bytes
    _max_bytes = _DEFAULT_MAX_BYTES if max_bytes is None else max_bytes
    if _original_conv3d is not None:
        return True
    if _onednn_active():
        return False
    _original_conv3d = getattr(torch.conv3d, _ORIGINAL_ATTR, torch.conv3d)
    setattr(_wrapper, _ORIGINAL_ATTR, _original_conv3d)
    _register_scripted_as_builtin()
    F.conv3d = _wrapper
    torch.conv3d = _wrapper
    return True


def _register_scripted_as_builtin():
    """Make TorchScript compile calls to the wrapper as the builtin aten::conv3d, as it
    does the function the wrapper replaces: a scripted model then runs the native
    convolution (without slabs) instead of failing to compile the wrapper."""
    try:
        from torch.jit._builtins import _register_builtin
    except ImportError:  # PyTorch without TorchScript
        return
    _register_builtin(_wrapper, 'aten::conv3d')
