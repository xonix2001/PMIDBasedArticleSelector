import requests
from curl_cffi import requests as cffi_requests # 用于下载 PDF
import os
import re

# 之前的配置
MY_VERIFIED_MIRROR = "https://sci-hub.usualwant.com"

def get_doi_from_pmid(pmid):

    pmid = str(pmid).strip()
    # NCBI ID Converter API 地址
    api_url = f"https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/?tool=my_tool&email=my_email@example.com&ids={pmid}&format=json"
    
    try:
        resp = requests.get(api_url, timeout=10)
        data = resp.json()
        
        # 解析返回的 JSON
        if "records" in data and len(data["records"]) > 0:
            record = data["records"][0]
            if "doi" in record:
                print(f"[*] 转换成功: PMID {pmid} -> DOI {record['doi']}")
                return record['doi']
            else:
                print(f"[!] 该 PMID {pmid} 没有对应的 DOI 记录。")
                return None
    except Exception as e:
        print(f"[!] PMID 转换出错: {e}")
        return None

def custom_scidownl(identifier, id_type="doi", output_folder="./paper", proxy=None):
    """
    智能下载器：支持 DOI 或 PMID
    """
    # 1. 如果输入是 PMID，先转成 DOI
    target_doi = identifier
    if id_type.lower() == "pmid":
        target_doi = get_doi_from_pmid(identifier)
        if not target_doi:
            print("[X] 无法获取 DOI，跳过下载。")
            return False

    # 2. 接下来的逻辑和之前一样 (复用之前的 DOI 下载逻辑)
    if not os.path.exists(output_folder):
        os.makedirs(output_folder)

    clean_doi = target_doi.replace("https://doi.org/", "").strip()
    target_link = f"{MY_VERIFIED_MIRROR}/{clean_doi}"
    
    print(f"[*] 开始下载: {clean_doi} ...")
    
    try:
        proxies = {"http": proxy, "https": proxy} if proxy else None
        
        # 使用 curl_cffi 模拟浏览器
        resp = cffi_requests.get(target_link, impersonate="chrome110", proxies=proxies, timeout=30)
        
        if resp.status_code != 200:
            print(f"   [!] 连接镜像失败 (Code: {resp.status_code})")
            return False

        # 解析 PDF
        pdf_url = None
        match = re.search(r'src="([^"]+\.pdf.*?)"', resp.text)
        if not match:
             match = re.search(r'id="pdf".*?src="(.*?)"', resp.text)
        
        if match:
            raw_url = match.group(1)
            if raw_url.startswith("//"): pdf_url = "https:" + raw_url
            elif raw_url.startswith("/"): pdf_url = MY_VERIFIED_MIRROR + raw_url
            else: pdf_url = raw_url
            pdf_url = pdf_url.split("#")[0]

            # 下载文件
            pdf_resp = cffi_requests.get(pdf_url, impersonate="chrome110", proxies=proxies, timeout=60)
            safe_filename = identifier.replace('/', '_')
            # ⚠️ 文件名优化：可以用 PMID 作为文件名，方便你通过 PubMed 查找
            filename = f"{output_folder}/{safe_filename}.pdf"
            
            with open(filename, "wb") as f:
                f.write(pdf_resp.content)
            print(f"   [√] 下载成功: {filename}")
            return True
        else:
            print("   [!] 未找到 PDF 链接。")
            return False

    except Exception as e:
        print(f"   [!] 下载过程出错: {e}")
        return False

# ==========================================
# 测试代码
# ==========================================
if __name__ == "__main__":
    my_proxy = "http://127.0.0.1:7890" # 建议开启
    
    # 混合列表：既有 DOI 也有 PMID
    tasks = [
        {"id": "31932788", "type": "pmid"},  # 这是一个 PMID
        {"id": "10.1038/s41586-020-2649-2", "type": "doi"} # 这是一个 DOI
    ]

    for task in tasks:
        custom_scidownl(task["id"], id_type=task["type"], output_folder="./papers", proxy=my_proxy)