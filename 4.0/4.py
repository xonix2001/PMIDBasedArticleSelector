import requests
from curl_cffi import requests as cffi_requests
from bs4 import BeautifulSoup
import os
import re
import time
import sys

# ================= 配置区域 =================
# 你的代理 (Clash/v2ray 默认端口通常是 7890)
PROXY_URL = "http://127.0.0.1:7890"

# 下载保存目录
SAVE_DIR = "./pubmed_downloads"

# 极速镜像 (你的私藏镜像)
FAST_MIRROR = "https://sci-hub.usualwant.com"

# Anna's Archive 镜像池
ANNA_MIRRORS = [
    "https://zh.annas-archive.li", 
    "https://annas-archive.li",
    "https://annas-archive.org"
]
# ===========================================

def parse_pubmed_txt(file_path):
    """
    解析 PubMed 导出的 txt 文件
    支持格式：
    1. 纯 PMID 列表 (每行一个数字)
    2. PubMed Summary 格式 (尝试提取行首的 PMID)
    """
    pmid_list = []
    
    if not os.path.exists(file_path):
        print(f"[!] 错误：文件未找到 -> {file_path}")
        return []

    print(f"[*] 正在读取文件: {file_path} ...")
    
    with open(file_path, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line: continue
            
            # 逻辑：提取行内的连续数字
            # PubMed 导出的 PMID List 通常每行就是一个纯数字
            if line.isdigit():
                pmid_list.append(line)
            else:
                # 尝试处理复杂格式 (如 "1. 31932788")
                # 提取行中独立的 7-9 位数字
                match = re.search(r'\b(\d{7,9})\b', line)
                if match:
                    pmid_list.append(match.group(1))
    
    # 去重
    pmid_list = list(set(pmid_list))
    print(f"[√] 成功提取 {len(pmid_list)} 个唯一的 PMID。")
    return pmid_list

def get_doi_from_pmid(pmid):
    """ 将 PMID 转换为 DOI (NCBI API) """
    pmid = str(pmid).strip()
    api_url = f"https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/?tool=my_tool&email=my_email@example.com&ids={pmid}&format=json"
    try:
        resp = requests.get(api_url, timeout=10)
        data = resp.json()
        if "records" in data and len(data["records"]) > 0:
            record = data["records"][0]
            if "doi" in record:
                return record['doi']
    except Exception:
        pass
    return None

def download_via_fast_mirror(doi, proxies):
    """ [策略 1] 极速 Sci-Hub 镜像 """
    clean_doi = doi.replace("https://doi.org/", "").strip()
    target_link = f"{FAST_MIRROR}/{clean_doi}"
    
    try:
        resp = cffi_requests.get(target_link, impersonate="chrome110", proxies=proxies, timeout=20)
        if resp.status_code != 200: return None

        pdf_url = None
        match = re.search(r'src="([^"]+\.pdf.*?)"', resp.text)
        if not match: match = re.search(r'id="pdf".*?src="(.*?)"', resp.text)
        
        if match:
            raw_url = match.group(1)
            if raw_url.startswith("//"): pdf_url = "https:" + raw_url
            elif raw_url.startswith("/"): pdf_url = FAST_MIRROR + raw_url
            else: pdf_url = raw_url
            
            return cffi_requests.get(pdf_url, impersonate="chrome110", proxies=proxies, timeout=60).content
    except Exception:
        pass
    return None

def download_via_anna(doi, proxies):
    """ [策略 2] Anna's Archive (针对新文章) """
    clean_doi = doi.replace("https://doi.org/", "").strip()
    
    for base_url in ANNA_MIRRORS:
        try:
            target_url = f"{base_url}/scidb/{clean_doi}"
            resp = cffi_requests.get(target_url, impersonate="chrome120", proxies=proxies, timeout=20, verify=False)
            if resp.status_code != 200: continue

            soup = BeautifulSoup(resp.text, 'html.parser')
            download_url = None
            
            # 找下载链接
            for a in soup.find_all('a'):
                if a.get_text() and "下载" in a.get_text():
                    download_url = a.get('href')
                    break
            if not download_url:
                for a in soup.select('ul li a'):
                    href = a.get('href', '')
                    if href.startswith('http') and 'scihub' not in href and 'doi.org' not in href:
                        download_url = href
                        break

            if download_url:
                file_resp = cffi_requests.get(download_url, impersonate="chrome120", proxies=proxies, timeout=120, verify=False)
                if file_resp.status_code == 200 and file_resp.content.startswith(b'%PDF'):
                    return file_resp.content
        except Exception:
            continue
    return None

def process_single_pmid(pmid, current_idx, total):
    """ 处理单个 PMID 的主流程 """
    safe_name = f"{pmid}.pdf"
    save_path = os.path.join(SAVE_DIR, safe_name)
    
    print(f"\n[{current_idx}/{total}] 正在处理 PMID: {pmid}")
    
    if os.path.exists(save_path):
        print(f"   [skip] 文件已存在，跳过。")
        return

    # 1. 转换 DOI
    print(f"   -> 正在获取 DOI...")
    doi = get_doi_from_pmid(pmid)
    if not doi:
        print(f"   [!] 无法找到对应的 DOI，可能不是 SCI 论文或未收录。")
        return

    # 2. 下载
    print(f"   -> 目标 DOI: {doi}")
    proxies = {"http": PROXY_URL, "https": PROXY_URL} if PROXY_URL else None
    
    # 优先尝试极速通道
    content = download_via_fast_mirror(doi, proxies)
    
    # 失败则尝试 Anna
    if not content:
        print(f"   -> 极速通道未命中，尝试全能通道 (Anna)...")
        content = download_via_anna(doi, proxies)
    
    # 3. 保存
    if content:
        with open(save_path, "wb") as f:
            f.write(content)
        print(f"   [√] 下载成功！已保存为: {safe_name}")
    else:
        print(f"   [X] 下载失败：所有通道均无资源。")

# ================= 主程序入口 =================
if __name__ == "__main__":
    print("=== PubMed 批量下载器 (By PhD Candidate) ===")
    
    # 1. 检查保存目录
    if not os.path.exists(SAVE_DIR):
        os.makedirs(SAVE_DIR)
        
    # 2. 获取文件路径
    # 你可以直接在代码里写死文件名，或者运行时拖入文件
    input_file = input("请将 PubMed 生成的 txt 文件拖入此处 (并按回车): ").strip()
    
    # 处理拖入文件时可能产生的引号
    if input_file.startswith('"') and input_file.endswith('"'):
        input_file = input_file[1:-1]
        
    # 3. 解析并下载
    pmid_list = parse_pubmed_txt(input_file)
    
    if pmid_list:
        print(f"\n=== 开始批量任务 (共 {len(pmid_list)} 篇) ===")
        print("提示：按 Ctrl+C 可随时终止任务")
        
        for i, pmid in enumerate(pmid_list):
            try:
                process_single_pmid(pmid, i+1, len(pmid_list))
                # 稍微休息一下，做个有礼貌的爬虫
                time.sleep(1) 
            except KeyboardInterrupt:
                print("\n[!] 用户强制停止任务。")
                break
            except Exception as e:
                print(f"   [!] 发生未知错误: {e}")
        
        print("\n=== 所有任务处理完毕 ===")
    else:
        print("[!] 文件为空或格式不正确。")