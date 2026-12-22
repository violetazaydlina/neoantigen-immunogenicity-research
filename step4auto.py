import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
import argparse
from pathlib import Path

def fig_1(input_csv, neoapred_foreignness):
    # 1. Налаштування стилю візуалізації (для наукових робіт)
    plt.style.use("seaborn-v0_8-whitegrid")
    plt.rcParams["font.family"] = "DejaVu Sans"
    plt.rcParams["font.size"] = 11

    # 2. Завантаження обох датасетів
    df_netmhc = pd.read_csv(input_csv)
    df_neoad = pd.read_csv(neoapred_foreignness)

    # 3. Об'єднання таблиць (злиття за унікальним індексом зразка / ID)
    merged_df = pd.merge(
        df_netmhc[
            df_netmhc["peptide_orign"].astype(str).str.lower().str.contains("mut")
        ],
        df_neoad,
        on="necid_row_idx",
        how="inner",
        suffixes=("_netmhc", "_neoad"),
    )

    # print(f"Успішно об'єднано даних. Загальна кількість пар: {len(merged_df)}")
    # 4. Очищення та підготовка даних для аналізу
    merged_df["ic50"] = pd.to_numeric(merged_df["ic50"], errors="coerce")
    merged_df["Foreignness_Score"] = pd.to_numeric(
        merged_df["Foreignness_Score"], errors="coerce"
    )
    merged_df = merged_df.dropna(subset=["ic50", "Foreignness_Score", "response"])

    # 5. Створення графіку
    fig, ax = plt.subplots(figsize=(8, 7))

    # Загальна єдина палітра для всього скрипта: Зелений для P (позитивні), Червоний для N (негативні)
    palette_dict = {"P": "#2ca02c", "N": "#d62728"}

    # Scatter Plot (Foreignness Score vs IC50)
    sns.scatterplot(
        data=merged_df,
        x="Foreignness_Score",
        y="ic50",
        hue="response",
        hue_order=["P", "N"],
        palette=palette_dict,
        alpha=0.7,
        s=60,
        ax=ax,
    )

    ax.axhline(
        y=50,
        color="gray",
        linestyle="--",
        alpha=0.7,
        label="Поріг сильної афінності (50 нМ)",
    )
    ax.set_yscale("log")
    ax.set_title(
        "Зіставлення індексу чужорідності та афінності ($\mathbf{ic{50}}$)",
        fontsize=13,
        pad=10,
    )
    ax.set_xlabel("Просторовий індекс чужорідності (Foreignness Score)", fontsize=11)
    ax.set_ylabel("Афінність зв'язування $\mathbf{ic{50}}$ (нМ, лог. шкала)", fontsize=11)

    # Коректно підписуємо поріг, P та N
    handles, _ = ax.get_legend_handles_labels()
    ax.legend(
        handles=handles,
        labels=[
            "Поріг сильної афінності (50 нМ)",
            "Позитивні неоантигени (P)",
            "Негативні пептиди (N)",
        ],
        title="Статус та поріг",
    )
    # Збереження зображення
    output_path = "./data/processed/Neoantigen_Comprehensive_Analysis.png"
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    print(f"Графік успішно зберечено у файл: {output_path}")

    plt.show()

def main():
    parser = argparse.ArgumentParser(
        description="/"
    )
    parser.add_argument("input_csv", type=Path, help="NECID results CSV file")
    parser.add_argument("neoapred_foreignness", type=Path, help="Foreignness/MhcPep_foreignness.csv")
    args = parser.parse_args()

    # output_path = args.output or args.input_csv.with_name(
    #     "{}_binding.csv".format(args.input_csv.stem)
    # )
    print(args.input_csv)
    print(args.neoapred_foreignness)
    try:
        fig_1(args.input_csv, args.neoapred_foreignness)
    except ValueError as error:
        parser.error(str(error))

if __name__ == "__main__":
    main()