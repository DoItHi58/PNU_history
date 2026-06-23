"""Train a GATv2 encoder for spatial transcriptomics representation learning."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import torch
import torch.nn.functional as F
from torch_geometric.data import Batch, Data
from torch_geometric.loader import DataLoader
from torch_geometric.nn import GATv2Conv
from torch_geometric.utils import dropout_adj


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", nargs="+", required=True, type=Path, help="Processed .h5ad files")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--in-channels", type=int, default=None, help="Defaults to the feature count in the first .h5ad")
    parser.add_argument("--hidden-channels", type=int, default=512)
    parser.add_argument("--out-channels", type=int, default=128)
    parser.add_argument("--heads", type=int, default=4)
    parser.add_argument("--node-mask-rate", type=float, default=0.1)
    parser.add_argument("--edge-drop-rate", type=float, default=0.2)
    parser.add_argument("--temperature", type=float, default=0.15)
    parser.add_argument("--lambda-ot", type=float, default=0.001)
    parser.add_argument("--spatial-gamma", type=float, default=0.001)
    parser.add_argument("--learning-rate", type=float, default=1e-3)
    parser.add_argument("--epochs", type=int, default=300)
    parser.add_argument("--device", default="auto", choices=["auto", "cpu", "cuda"])
    return parser.parse_args()


def choose_device(name: str) -> torch.device:
    if name == "auto":
        name = "cuda" if torch.cuda.is_available() else "cpu"
    return torch.device(name)


def load_h5ad_to_pyg(file_path: Path, batch_id: int, device: torch.device) -> tuple[Data, sc.AnnData]:
    adata = sc.read_h5ad(file_path)

    if sp.issparse(adata.X):
        x_array = adata.X.toarray()
    else:
        x_array = np.asarray(adata.X)
    x = torch.tensor(x_array, dtype=torch.float)

    if "spatial_connectivities" not in adata.obsp:
        raise KeyError(f"{file_path} does not contain adata.obsp['spatial_connectivities'].")
    if "spatial" not in adata.obsm:
        raise KeyError(f"{file_path} does not contain adata.obsm['spatial'].")

    coo = sp.coo_matrix(adata.obsp["spatial_connectivities"])
    edge_index = torch.tensor(np.vstack([coo.row, coo.col]), dtype=torch.long)
    spatial_coords = torch.tensor(adata.obsm["spatial"], dtype=torch.float)
    batch_labels = torch.full((x.size(0),), batch_id, dtype=torch.long)

    data = Data(x=x, edge_index=edge_index, pos=spatial_coords, batch_label=batch_labels).to(device)
    return data, adata


def augment_view(data: Data, node_mask_rate: float, edge_drop_rate: float) -> tuple[torch.Tensor, torch.Tensor]:
    mask = torch.rand(data.x.size(), device=data.x.device) > node_mask_rate
    aug_x = data.x * mask.float()
    aug_edge_index, _ = dropout_adj(
        data.edge_index,
        p=edge_drop_rate,
        force_undirected=True,
        num_nodes=data.num_nodes,
        training=True,
    )
    return aug_x, aug_edge_index


class HybridGATEncoder(torch.nn.Module):
    def __init__(
        self,
        in_channels: int,
        hidden_channels: int,
        out_channels: int,
        heads: int,
        spatial_gamma: float,
    ) -> None:
        super().__init__()
        self.spatial_gamma = spatial_gamma
        self.ln1 = torch.nn.LayerNorm(in_channels)
        self.ln2 = torch.nn.LayerNorm(hidden_channels * heads)
        self.conv1 = GATv2Conv(in_channels, hidden_channels, heads=heads, concat=True, edge_dim=1)
        self.res1 = torch.nn.Linear(in_channels, hidden_channels * heads)
        self.conv2 = GATv2Conv(hidden_channels * heads, out_channels, heads=heads, concat=False, edge_dim=1)
        self.res2 = torch.nn.Linear(hidden_channels * heads, out_channels)
        self.proj_head = torch.nn.Sequential(
            torch.nn.Linear(out_channels, out_channels),
            torch.nn.LayerNorm(out_channels),
            torch.nn.ELU(),
            torch.nn.Linear(out_channels, out_channels),
        )

    def forward(
        self,
        x: torch.Tensor,
        edge_index: torch.Tensor,
        pos: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        row, col = edge_index
        dist = torch.norm(pos[row] - pos[col], p=2, dim=1).unsqueeze(-1)
        edge_attr = torch.log(dist + 1.0) * self.spatial_gamma

        x_norm1 = self.ln1(x)
        h1 = F.elu(self.conv1(x_norm1, edge_index, edge_attr=edge_attr)) + self.res1(x_norm1)
        x_norm2 = self.ln2(h1)
        z = self.conv2(x_norm2, edge_index, edge_attr=edge_attr) + self.res2(x_norm2)
        z_proj = self.proj_head(z)
        return z, z_proj


def stable_info_nce_loss(z1_proj: torch.Tensor, z2_proj: torch.Tensor, tau: float) -> torch.Tensor:
    z1_proj = F.normalize(z1_proj, dim=1)
    z2_proj = F.normalize(z2_proj, dim=1)
    logits = torch.mm(z1_proj, z2_proj.t()) / tau
    labels = torch.arange(z1_proj.size(0), device=z1_proj.device)
    return F.cross_entropy(logits, labels)


def sinkhorn_loss(z: torch.Tensor, batch_labels: torch.Tensor, epsilon: float = 0.5, n_iters: int = 10) -> torch.Tensor:
    unique_batches = torch.unique(batch_labels)
    if len(unique_batches) < 2:
        return torch.tensor(0.0, device=z.device, requires_grad=True)

    total_loss = torch.tensor(0.0, device=z.device)
    z_anchor = z[batch_labels == unique_batches[0]]

    for batch_id in unique_batches[1:]:
        z_target = z[batch_labels == batch_id]
        z_a_norm = F.normalize(z_anchor, p=2, dim=1)
        z_t_norm = F.normalize(z_target, p=2, dim=1)
        cost = torch.cdist(z_a_norm, z_t_norm, p=2) ** 2
        kernel = torch.exp(-cost / epsilon)

        u = torch.ones(len(z_a_norm), device=z.device) / len(z_a_norm)
        v = torch.ones(len(z_t_norm), device=z.device) / len(z_t_norm)
        for _ in range(n_iters):
            u = 1.0 / (torch.matmul(kernel, v) + 1e-8)
            v = 1.0 / (torch.matmul(kernel.t(), u) + 1e-8)

        plan = torch.diag(u) @ kernel @ torch.diag(v)
        total_loss = total_loss + torch.sum(plan * cost)

    return total_loss


def save_results(
    model: HybridGATEncoder,
    data_list: list[Data],
    adata_list: list[sc.AnnData],
    input_paths: list[Path],
    loss_history: list[dict[str, float]],
    output_dir: Path,
    config: dict[str, object],
) -> None:
    model.eval()
    output_dir.mkdir(parents=True, exist_ok=True)
    device = next(model.parameters()).device
    batch_data = Batch.from_data_list(data_list).to(device)

    with torch.no_grad():
        embeddings, _ = model(batch_data.x, batch_data.edge_index, batch_data.pos)

    embeddings_cpu = embeddings.cpu().numpy()
    torch.save(model.state_dict(), output_dir / "gat_spatial_model.pt")

    start_idx = 0
    for adata, input_path in zip(adata_list, input_paths):
        n_spots = adata.n_obs
        adata.obsm["X_gat"] = embeddings_cpu[start_idx : start_idx + n_spots]
        adata.write_h5ad(output_dir / f"integrated_{input_path.stem}.h5ad")
        start_idx += n_spots

    pd.DataFrame(loss_history).to_csv(output_dir / "training_log.csv", index=False)
    with (output_dir / "config.json").open("w", encoding="utf-8") as f:
        json.dump(config, f, indent=2)


def train(args: argparse.Namespace) -> None:
    device = choose_device(args.device)
    output_dir = args.output_dir

    config = vars(args).copy()
    config["inputs"] = [str(path) for path in args.inputs]
    config["output_dir"] = str(output_dir)

    data_list: list[Data] = []
    adata_list: list[sc.AnnData] = []
    for batch_id, input_path in enumerate(args.inputs):
        data, adata = load_h5ad_to_pyg(input_path, batch_id=batch_id, device=device)
        data_list.append(data)
        adata_list.append(adata)

    in_channels = args.in_channels or data_list[0].num_node_features
    if any(data.num_node_features != in_channels for data in data_list):
        raise ValueError("All input .h5ad files must have the same number of features.")
    config["in_channels"] = in_channels

    model = HybridGATEncoder(
        in_channels,
        args.hidden_channels,
        args.out_channels,
        args.heads,
        args.spatial_gamma,
    ).to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=args.learning_rate)

    loader = DataLoader(data_list, batch_size=len(data_list), shuffle=True)
    loss_history: list[dict[str, float]] = []
    model.train()

    for epoch in range(1, args.epochs + 1):
        total_loss_val = 0.0
        total_nce_val = 0.0
        total_ot_val = 0.0

        for batch in loader:
            batch = batch.to(device)
            optimizer.zero_grad()
            x1, edge1 = augment_view(batch, args.node_mask_rate, args.edge_drop_rate)
            x2, edge2 = augment_view(batch, args.node_mask_rate, args.edge_drop_rate)

            z1, z1_proj = model(x1, edge1, batch.pos)
            z2, z2_proj = model(x2, edge2, batch.pos)
            loss_nce = stable_info_nce_loss(z1_proj, z2_proj, tau=args.temperature)

            z_orig, _ = model(batch.x, batch.edge_index, batch.pos)
            loss_ot = sinkhorn_loss(z_orig, batch.batch)
            loss = loss_nce + args.lambda_ot * loss_ot

            loss.backward()
            optimizer.step()

            total_loss_val += float(loss.item())
            total_nce_val += float(loss_nce.item())
            total_ot_val += float(loss_ot.item())

        loss_history.append(
            {
                "epoch": epoch,
                "total_loss": total_loss_val,
                "nce_loss": total_nce_val,
                "ot_loss": total_ot_val,
            }
        )

        if epoch % 10 == 0 or epoch == 1:
            print(
                f"Epoch {epoch:03d}/{args.epochs} | "
                f"Total {total_loss_val:.4f} | NCE {total_nce_val:.4f} | OT {total_ot_val:.4f}"
            )

    save_results(model, data_list, adata_list, args.inputs, loss_history, output_dir, config)
    print(f"Saved model, integrated h5ad files, log, and config to {output_dir}")


def main() -> None:
    train(parse_args())


if __name__ == "__main__":
    main()
