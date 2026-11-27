"""Core RNA-seq prediction architectures. Requires PyTorch only.

Shuffled is an input control: shuffle the inserted-region DNA bases before
passing the sequence to RNAOnlyModel; it has no separate architecture.
"""

import torch
from torch import nn
from torch.nn import functional as F


class ResidualBlock(nn.Module):
    def __init__(self, in_channels, out_channels, kernel_size=3, dilation=1):
        super().__init__()
        padding = (kernel_size - 1) * dilation // 2
        self.conv1 = nn.Conv1d(in_channels, out_channels, kernel_size,
                               padding=padding, dilation=dilation)
        self.bn1 = nn.BatchNorm1d(out_channels)
        self.conv2 = nn.Conv1d(out_channels, out_channels, kernel_size,
                               padding=padding, dilation=dilation)
        self.bn2 = nn.BatchNorm1d(out_channels)
        self.match_channels = (nn.Conv1d(in_channels, out_channels, 1)
                               if in_channels != out_channels else None)

    def forward(self, x):
        identity = x if self.match_channels is None else self.match_channels(x)
        out = F.relu(self.bn1(self.conv1(x)))
        out = self.bn2(self.conv2(out))
        return F.relu(out + identity)


class SequenceEncoder(nn.Module):
    def __init__(self, seq_len=16384):
        super().__init__()
        self.seq_len = seq_len
        self.conv_init = nn.Sequential(
            nn.Conv1d(4, 64, kernel_size=15, padding=7),
            nn.BatchNorm1d(64), nn.ReLU(), nn.MaxPool1d(2, 2),
        )
        self.res_blocks = nn.ModuleList([
            ResidualBlock(64, 128, kernel_size=5), nn.MaxPool1d(2, 2),
            ResidualBlock(128, 256, kernel_size=5), nn.MaxPool1d(2, 2),
            ResidualBlock(256, 384, kernel_size=5), nn.MaxPool1d(2, 2),
            ResidualBlock(384, 512, kernel_size=3, dilation=2),
            ResidualBlock(512, 512, kernel_size=3, dilation=4),
            ResidualBlock(512, 512, kernel_size=3, dilation=8),
            ResidualBlock(512, 512, kernel_size=3, dilation=16),
            ResidualBlock(512, 512, kernel_size=3, dilation=32),
        ])

    def forward(self, x):
        x = self.conv_init(x)
        for layer in self.res_blocks:
            x = layer(x)
        return x


class RNAOnlyModel(nn.Module):
    """No Hi-C: sequence (B, 4, 16384) -> RNA signal (B, 1024, 1)."""

    def __init__(self, seq_len=16384, n_bins=1024):
        super().__init__()
        self.seq_len = seq_len
        self.n_bins = n_bins
        self.seq_encoder = SequenceEncoder(seq_len=seq_len)
        self.output_conv = nn.Sequential(
            nn.Conv1d(512, 256, 1), nn.ReLU(), nn.Dropout(0.2),
            nn.Conv1d(256, 1, 1),
        )

    def forward(self, sequence):
        return self.output_conv(self.seq_encoder(sequence)).permute(0, 2, 1)


class ResBlock2D(nn.Module):
    def __init__(self, in_channels, out_channels):
        super().__init__()
        self.conv = nn.Sequential(
            nn.Conv2d(in_channels, out_channels, 3, padding=1),
            nn.BatchNorm2d(out_channels), nn.ReLU(),
            nn.Conv2d(out_channels, out_channels, 3, padding=1),
            nn.BatchNorm2d(out_channels),
        )
        self.shortcut = (nn.Identity() if in_channels == out_channels
                         else nn.Conv2d(in_channels, out_channels, 1))
        self.relu = nn.ReLU()

    def forward(self, x):
        return self.relu(self.conv(x) + self.shortcut(x))


class HiCEncoderDiagonal(nn.Module):
    def __init__(self, n_diagonals=50, hidden_dim=64, output_dim=64):
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Conv1d(n_diagonals, hidden_dim, 5, padding=2),
            nn.BatchNorm1d(hidden_dim), nn.ReLU(),
            nn.Conv1d(hidden_dim, hidden_dim, 5, padding=2),
            nn.BatchNorm1d(hidden_dim), nn.ReLU(),
            nn.Conv1d(hidden_dim, output_dim, 3, padding=1),
            nn.BatchNorm1d(output_dim), nn.ReLU(),
        )

    def forward(self, x):
        return self.encoder(x.permute(0, 2, 1))


class HiCEncoderMatrix(nn.Module):
    def __init__(self, input_size=32, hidden_dim=64, output_dim=128):
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Conv2d(1, hidden_dim, 3, padding=1),
            nn.BatchNorm2d(hidden_dim), nn.ReLU(),
            ResBlock2D(hidden_dim, hidden_dim), nn.MaxPool2d(2, 2),
            ResBlock2D(hidden_dim, hidden_dim * 2), nn.MaxPool2d(2, 2),
            ResBlock2D(hidden_dim * 2, hidden_dim * 2), nn.MaxPool2d(2, 2),
            ResBlock2D(hidden_dim * 2, hidden_dim * 4),
            nn.AdaptiveAvgPool2d(1),
        )
        self.projection = nn.Sequential(
            nn.Flatten(), nn.Linear(hidden_dim * 4, output_dim),
            nn.ReLU(), nn.Dropout(0.2),
        )

    def forward(self, x):
        if x.dim() == 3:
            x = x.unsqueeze(1)
        return self.projection(self.encoder(x))


class CombinedHiCFusion(nn.Module):
    def __init__(self, diagonal_dim=64, matrix_dim=128, n_bins=1024,
                 output_dim=128):
        super().__init__()
        self.n_bins = n_bins
        self.matrix_broadcast = nn.Sequential(
            nn.Linear(matrix_dim, 64 * n_bins), nn.ReLU(),
        )
        self.fusion = nn.Sequential(
            nn.Conv1d(diagonal_dim + 64, output_dim, 1),
            nn.BatchNorm1d(output_dim), nn.ReLU(), nn.Dropout(0.2),
        )

    def forward(self, diagonal_feat, matrix_feat):
        matrix_feat = self.matrix_broadcast(matrix_feat)
        matrix_feat = matrix_feat.view(diagonal_feat.shape[0], 64, self.n_bins)
        return self.fusion(torch.cat([diagonal_feat, matrix_feat], dim=1))


class MultiModalFusionCombined(nn.Module):
    def __init__(self, seq_channels=512, hic_channels=128,
                 output_channels=512):
        super().__init__()
        channels = seq_channels + hic_channels
        self.fusion = nn.Sequential(
            nn.Conv1d(channels, output_channels, 1),
            nn.BatchNorm1d(output_channels), nn.ReLU(), nn.Dropout(0.2),
        )
        self.gate = nn.Sequential(
            nn.Conv1d(channels, output_channels, 1), nn.Sigmoid(),
        )

    def forward(self, seq_features, hic_features, use_gate=True):
        combined = torch.cat([seq_features, hic_features], dim=1)
        fused = self.fusion(combined)
        return fused * self.gate(combined) if use_gate else fused


class RNAWithHiCCombined(nn.Module):
    """Combined: DNA (B,4,16384), diagonal (B,1024,50), matrix (B,32,32)."""

    def __init__(self, seq_len=16384, n_bins=1024, n_diagonals=50,
                 matrix_size=32):
        super().__init__()
        self.seq_len = seq_len
        self.n_bins = n_bins
        self.seq_encoder = SequenceEncoder(seq_len=seq_len)
        self.diagonal_encoder = HiCEncoderDiagonal(n_diagonals, 64, 64)
        self.matrix_encoder = HiCEncoderMatrix(matrix_size, 64, 128)
        self.hic_fusion = CombinedHiCFusion(64, 128, n_bins, 128)
        self.multimodal_fusion = MultiModalFusionCombined(512, 128, 512)
        self.output_conv = nn.Sequential(
            nn.Conv1d(512, 256, 1), nn.ReLU(), nn.Dropout(0.2),
            nn.Conv1d(256, 1, 1),
        )

    def forward(self, sequence, hic_diagonal, hic_matrix):
        seq_feat = self.seq_encoder(sequence)
        diagonal_feat = self.diagonal_encoder(hic_diagonal)
        matrix_feat = self.matrix_encoder(hic_matrix)
        hic_feat = self.hic_fusion(diagonal_feat, matrix_feat)
        fused = self.multimodal_fusion(seq_feat, hic_feat)
        return self.output_conv(fused).permute(0, 2, 1)
