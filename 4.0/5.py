import paperscraper
from paperscraper.pdf import save_pdf
import pandas as pd
import os

# 配置搜索关键词
# 比如：神经科学中的深度学习应用
keyword = "Deep Learning Neuroscience"

# 输出目录
output_dir = "./paperscraper_results"
if not os.path.exists(output_dir):
    os.makedirs(output_dir)

print(f"[*] 正在搜索关键词: {keyword} ...")

# --- 核心函数 ---
# paperscraper.search_papers 会执行搜索，并尝试下载 OA 论文
# search_type='google' (谷歌学术), 'arxiv', 'pubmed' 等
# 注意：Google 学术反爬极其严格，如果在国内建议挂全局代理，或者改用 'arxiv'/'pubmed'
papers_data = paperscraper.search_papers(
    keyword,
    limit=10,                # 只要前 10 篇 (测试时别设太大，防止封 IP)
    pdir=output_dir,         # PDF 下载保存路径
    search_type="google",    # 推荐先用 'arxiv' 或 'pubmed' 测试，'google' 需运气
)

# --- 结果处理 ---
# papers_data 是一个字典列表，我们把它转成 DataFrame 方便看
if papers_data:
    df = pd.DataFrame(papers_data)
    
    # 筛选出有 DOI 的数据
    # paperscraper 有时候抓下来没有 DOI，需要过滤一下
    if 'doi' in df.columns:
        df_clean = df.dropna(subset=['doi'])
        print(f"\n[√] 成功获取 {len(df_clean)} 篇文献元数据。")
        
        # 看看它帮我们自动下载了多少篇 (OA 论文)
        downloaded = df_clean[df_clean['downloaded'] == True]
        print(f"[√] 其中 {len(downloaded)} 篇已自动下载 (Open Access)。")
        
        # 剩下的就是付费墙文章 (Paywall)，需要交给我们的“黑科技”下载器
        pending = df_clean[df_clean['downloaded'] == False]
        print(f"[!] 剩下 {len(pending)} 篇付费文章需后续处理。")
        
        # 保存元数据到 Excel
        excel_path = f"{output_dir}/metadata.xlsx"
        df_clean.to_excel(excel_path, index=False)
        print(f"[*] 元数据已保存: {excel_path}")
    else:
        print("[!] 未找到 DOI 列，可能是数据源问题。")
else:
    print("[X] 未搜索到任何结果。")