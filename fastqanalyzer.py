import sys
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO
from io import StringIO
import os


class FASTQAnalyzer:
    """
    NGS FASTQ dosyaları üzerinde temel kalite kontrol yapmak için yazılmıştır.
    Biyoinformatik öğrenme sürecinde geliştirilmiştir.
    """

    def __init__(self, file_path=None, max_reads=8000):
        self.file_path = file_path
        self.max_reads = max_reads
        self.quality_data = None
        self.read_lengths = []

    def reset(self):
        """Yeni analiz için verileri temizler."""
        self.quality_data = None
        self.read_lengths = []

    def generate_demo_data(self):
        print("Demo modu: yapay FASTQ verisi oluşturuluyor...")
        demo_fastq = ""
        read_len = 150

        for i in range(100):
            seq = "".join(np.random.choice(['A', 'T', 'G', 'C'], read_len))
            q_scores = list(np.random.randint(30, 41, size=100)) + \
                       list(np.random.randint(15, 30, size=50))
            qual_str = "".join([chr(q + 33) for q in q_scores])
            demo_fastq += f"@READ_{i+1}\n{seq}\n+\n{qual_str}\n"

        return StringIO(demo_fastq)

    def load_data(self, is_demo=False):
        if is_demo:
            handle = self.generate_demo_data()
        else:
            if not self.file_path or not os.path.exists(self.file_path):
                print("Hata: FASTQ dosyası bulunamadı.")
                return False
            handle = open(self.file_path, "r")

        print(f"Veri okunuyor (maksimum {self.max_reads} read)...")
        qualities = []

        try:
            for i, record in enumerate(SeqIO.parse(handle, "fastq")):
                if i >= self.max_reads:
                    break
                qualities.append(record.letter_annotations["phred_quality"])
                self.read_lengths.append(len(record.seq))

            if not qualities:
                print("Uyarı: FASTQ boş veya format hatalı.")
                return False

            self.quality_data = pd.DataFrame(qualities)
            print(f"{len(self.quality_data)} read başarıyla işlendi.")
            return True

        except Exception as e:
            print(f"Beklenmedik hata: {e}")
            return False

        finally:
            if not is_demo:
                handle.close()

    def check_quality_thresholds(self):
        mean_scores = self.quality_data.mean(axis=0)
        low_quality = mean_scores[mean_scores < 20]

        print("\n--- QC Özet ---")
        print(f"Ortalama read uzunluğu: {np.mean(self.read_lengths):.1f} bp")

        if not low_quality.empty:
            start = low_quality.index[0]
            print(f"Kalite uyarısı: {start}. bazdan sonra Q20 altı.")
            print("Öneri: Trimming uygulanabilir.")
        else:
            print("Genel kalite iyi (Q20 altı bölge yok).")

    def plot_results(self, output_file="qc_plot.png"):
        plt.figure(figsize=(12, 6))
        plt.boxplot(self.quality_data.values, showfliers=False)
        plt.title("Per-base Quality Distribution")
        plt.xlabel("Read Position (bp)")
        plt.ylabel("Phred Score")
        plt.axhline(y=20, linestyle="--", alpha=0.5, label="Q20")
        plt.legend()

        step = max(1, self.quality_data.shape[1] // 20)
        plt.xticks(
            np.arange(0, self.quality_data.shape[1], step),
            np.arange(1, self.quality_data.shape[1] + 1, step)
        )

        plt.tight_layout()
        plt.savefig(output_file, dpi=300)
        print(f"Grafik kaydedildi: {output_file}")

if __name__ == "__main__":

    analyzer = FASTQAnalyzer()

    while True:
        print("\nFASTQ QC Tool")
        print("1 - Demo mode")
        print("2 - Input FASTQ file")
        print("3 - Help")
        print("0 - Exit")

        choice = input("Seçiminiz: ").strip()

        if choice == "0":
            print("Programdan çıkılıyor.")
            sys.exit(0)

        elif choice == "3":
            print("""
OPTIONS:
    1-)Demo mode
    2-)Input FASTQ file
    3 - Help
    0 - Exit           
            """)
            continue

        analyzer.reset()

        if choice == "1":
            success = analyzer.load_data(is_demo=True)

        elif choice == "2":
            file_path = input("FASTQ dosya yolunu girin: ").strip()
            analyzer.file_path = file_path
            success = analyzer.load_data()

        else:
            print("Geçersiz seçim.")
            continue

        if success:
            analyzer.check_quality_thresholds()
            analyzer.plot_results()

        input("\nMenüye dönmek için ENTER'a basın...")
