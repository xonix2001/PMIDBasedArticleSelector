import requests
from curl_cffi import requests as cffi_requests
from bs4 import BeautifulSoup
import os
import re
import time

# =================配置区域=================
# 你的代理 (Clash/v2ray 默认端口通常是 7890)
PROXY_URL = "http://127.0.0.1:7890"

# 极速镜像 (你的私藏镜像)
FAST_MIRROR = "https://sci-hub.usualwant.com"

# Anna's Archive 镜像池
ANNA_MIRRORS = [
    "https://zh.annas-archive.li", 
    "https://annas-archive.li",
    "https://annas-archive.org"
]
# =========================================

def get_doi_from_pmid(pmid):
    """ [辅助] 将 PMID 转换为 DOI """
    pmid = str(pmid).strip()
    api_url = f"https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/?tool=my_tool&email=my_email@example.com&ids={pmid}&format=json"
    try:
        resp = requests.get(api_url, timeout=10)
        data = resp.json()
        if "records" in data and len(data["records"]) > 0:
            record = data["records"][0]
            if "doi" in record:
                print(f"[*] 转换成功: PMID {pmid} -> DOI {record['doi']}")
                return record['doi']
    except Exception:
        pass
    print(f"[!] PMID {pmid} 转换失败或无对应 DOI")
    return None

def save_file(content, filename):
    """ [辅助] 保存文件 """
    with open(filename, "wb") as f:
        f.write(content)
    print(f"      [√] 成功保存: {filename}")

def download_via_fast_mirror(doi, proxies):
    """ [策略 1] 极速 Sci-Hub 镜像 """
    clean_doi = doi.replace("https://doi.org/", "").strip()
    target_link = f"{FAST_MIRROR}/{clean_doi}"
    
    print(f"   [1] 尝试极速通道: {FAST_MIRROR} ...")
    try:
        resp = cffi_requests.get(target_link, impersonate="chrome110", proxies=proxies, timeout=20)
        if resp.status_code != 200: return None

        # 解析
        pdf_url = None
        match = re.search(r'src="([^"]+\.pdf.*?)"', resp.text)
        if not match: match = re.search(r'id="pdf".*?src="(.*?)"', resp.text)
        
        if match:
            raw_url = match.group(1)
            if raw_url.startswith("//"): pdf_url = "https:" + raw_url
            elif raw_url.startswith("/"): pdf_url = FAST_MIRROR + raw_url
            else: pdf_url = raw_url
            
            # 下载
            return cffi_requests.get(pdf_url, impersonate="chrome110", proxies=proxies, timeout=60).content
    except Exception as e:
        print(f"      [-] 极速通道报错: {e}")
    
    return None

def download_via_anna(doi, proxies):
    """ [策略 2] Anna's Archive (针对新文章) """
    clean_doi = doi.replace("https://doi.org/", "").strip()
    print(f"   [2] 尝试全能通道 (Anna's Archive) ...")

    for base_url in ANNA_MIRRORS:
        try:
            target_url = f"{base_url}/scidb/{clean_doi}"
            # verify=False 避免 SSL 报错
            resp = cffi_requests.get(target_url, impersonate="chrome120", proxies=proxies, timeout=20, verify=False)
            
            if resp.status_code != 200: continue

            # 解析下载链接 (寻找含 "下载" 的链接)
            soup = BeautifulSoup(resp.text, 'html.parser')
            download_url = None
            
            # 优先找中文 "下载" 按钮
            for a in soup.find_all('a'):
                if a.get_text() and "下载" in a.get_text():
                    download_url = a.get('href')
                    break
            
            # 备选：找 partner server
            if not download_url:
                for a in soup.select('ul li a'):
                    href = a.get('href', '')
                    if href.startswith('http') and 'scihub' not in href and 'doi.org' not in href:
                        download_url = href
                        break

            if download_url:
                print(f"      [->] 捕获下载链: {base_url}")
                file_resp = cffi_requests.get(download_url, impersonate="chrome120", proxies=proxies, timeout=120, verify=False)
                if file_resp.status_code == 200 and file_resp.content.startswith(b'%PDF'):
                    return file_resp.content
        except Exception:
            continue
            
    return None

def smart_downloader(identifier, id_type="doi", output_folder="./papers"):
    """
    主入口函数
    """
    if not os.path.exists(output_folder): os.makedirs(output_folder)
    
    # 1. ID 预处理
    target_doi = identifier
    if id_type.lower() == "pmid":
        target_doi = get_doi_from_pmid(identifier)
    
    if not target_doi:
        print(f"[X] 跳过无效任务: {identifier}")
        return

    # 准备文件名 (优先使用用户输入的 ID 命名，如 31932788.pdf)
    safe_name = str(identifier).replace('/', '_')
    filename = f"{output_folder}/{safe_name}.pdf"
    
    if os.path.exists(filename):
        print(f"[skip] 文件已存在: {filename}")
        return

    print(f"[*] 开始处理: {target_doi}")
    proxies = {"http": PROXY_URL, "https": PROXY_URL} if PROXY_URL else None

    # 2. 执行策略
    content = None
    
    # 策略 A: 极速镜像
    content = download_via_fast_mirror(target_doi, proxies)
    
    # 策略 B: Anna's Archive (如果 A 失败)
    if not content:
        print("      [!] 极速通道未找到，切换到全能通道...")
        content = download_via_anna(target_doi, proxies)

    # 3. 保存结果
    if content:
        save_file(content, filename)
    else:
        print(f"[X] 下载失败: 所有通道均无资源 ({identifier})")

# ==========================================
# 批量测试
# ==========================================
if __name__ == "__main__":
    tasks = [
        # 1. 测试 PMID (会自动转 DOI -> 极速下载)
        {"id": "31932788", "type": "pmid"},
        
        # 2. 测试 2020年 DOI (极速下载)
        {"id": "10.1038/s41586-020-2649-2", "type": "doi"},
        
        # 3. 测试 2023年 新文章 (极速失败 -> 自动切 Anna 下载)
        {"id": "10.1038/s41586-023-06015-w", "type": "doi"} 
    ]

    print(f"=== 开始执行智能下载任务 (共 {len(tasks)} 个) ===")
    for t in tasks:
        smart_downloader(t["id"], t["type"])
        print("-" * 50)