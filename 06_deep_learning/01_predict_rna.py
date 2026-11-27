"""Run pretrained RNA-seq profile prediction on prepared NumPy arrays."""

import argparse
from pathlib import Path

import numpy as np
import torch

from model_architectures import RNAOnlyModel, RNAWithHiCCombined


def load_array(path, shape):
    array = np.load(path, mmap_mode="r")
    if array.ndim != len(shape) or any(
        expected is not None and actual != expected
        for actual, expected in zip(array.shape, shape)
    ):
        raise ValueError(f"{path}: expected shape {shape}, got {array.shape}")
    return array


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=("no_hic", "combined"), required=True)
    parser.add_argument("--sequences", required=True,
                        help=".npy array with shape (N, 16384, 4)")
    parser.add_argument("--diagonals", help=".npy array with shape (N, 1024, 50)")
    parser.add_argument("--matrices", help=".npy array with shape (N, 32, 32)")
    parser.add_argument("--output", required=True, help="Output .npy path")
    parser.add_argument("--batch-size", type=int, default=4)
    parser.add_argument("--device", default="cpu", help="cpu or cuda")
    args = parser.parse_args()

    if args.batch_size < 1:
        parser.error("--batch-size must be at least 1")
    if args.model == "combined" and (not args.diagonals or not args.matrices):
        parser.error("combined requires --diagonals and --matrices")

    root = Path(__file__).resolve().parent
    sequences = load_array(args.sequences, (None, 16384, 4))
    if len(sequences) == 0:
        parser.error("--sequences contains no samples")

    if args.model == "combined":
        diagonals = load_array(args.diagonals, (len(sequences), 1024, 50))
        matrices = load_array(args.matrices, (len(sequences), 32, 32))
        model = RNAWithHiCCombined()
    else:
        model = RNAOnlyModel()

    weights = root / "weights" / f"{args.model}.pt"
    model.load_state_dict(torch.load(weights, map_location="cpu", weights_only=True))
    device = torch.device(args.device)
    model.to(device).eval()

    output = np.empty((len(sequences), 1024, 1), dtype=np.float32)
    with torch.inference_mode():
        for start in range(0, len(sequences), args.batch_size):
            end = min(start + args.batch_size, len(sequences))
            seq = torch.from_numpy(np.asarray(sequences[start:end]).copy())
            seq = seq.permute(0, 2, 1).to(device=device, dtype=torch.float32)
            if args.model == "combined":
                diag = torch.from_numpy(np.asarray(diagonals[start:end]).copy())
                mat = torch.from_numpy(np.asarray(matrices[start:end]).copy())
                pred = model(seq, diag.to(device=device, dtype=torch.float32),
                             mat.to(device=device, dtype=torch.float32))
            else:
                pred = model(seq)
            output[start:end] = pred.cpu().numpy()

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.save(out_path, output)
    print(f"Saved {output.shape} predictions to {out_path}")


if __name__ == "__main__":
    main()
