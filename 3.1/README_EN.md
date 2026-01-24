<div align="center">

# 📚 PMIDBasedArticleSelector WebUI

**Intelligent Literature Screening Tool Based on PMID - Web Version**

[![Python](https://img.shields.io/badge/Python-3.9+-blue.svg)](https://www.python.org/downloads/)
[![Flask](https://img.shields.io/badge/Flask-3.1.0-green.svg)](https://flask.palletsprojects.com/)
[![License](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![GitHub stars](https://img.shields.io/github/stars/yourusername/PMIDBasedArticleSelector.svg)](https://github.com/yourusername/PMIDBasedArticleSelector/stargazers)

English | [中文](README.md)

</div>

---

## ✨ Overview

PMIDBasedArticleSelector WebUI is a modern web application designed for researchers to efficiently process and screen PubMed literature. Through a user-friendly web interface, researchers can easily batch retrieve literature information, intelligently filter high-quality papers, and obtain Chinese translated abstracts.

### 🎯 Key Features

- 🚀 **One-Click Start** - No complex configuration, ready to use
- 🌐 **Web Interface** - Modern UI supporting multiple concurrent users
- ⚡ **Real-time Feedback** - WebSocket real-time processing progress
- 🧠 **Smart Filtering** - Algorithm-based filtering by citations and journal quality
- 🌍 **AI Translation** - Integrated OpenAI for automatic English abstract translation
- 📊 **Rich Export** - Generate detailed Excel reports

---

## 🚀 Quick Start

### Method 1: Direct Run (Recommended)

```bash
# 1. Clone the project
git clone https://github.com/yourusername/PMIDBasedArticleSelector.git
cd PMIDBasedArticleSelector/3.1

# 2. One-click start (auto-install dependencies)
python run.py
```

### Method 2: Docker Deployment

```bash
# Using Docker Compose
docker-compose up -d

# Or using Docker
docker build -t pmid-selector .
docker run -p 5000:5000 pmid-selector
```

### 3. Access Application

Open browser and visit: **http://localhost:5000**

---

## 📋 Features

<table>
<tr>
<td width="50%">

### 🔍 Core Functions
- **Basic Info Processing** - Batch retrieve PMID literature basic information
- **Smart Filtering** - Filter quality literature by citations and journal quality
- **Extended Processing** - Get abstracts with AI Chinese translation
- **Batch Export** - Generate Excel reports with hyperlinks

</td>
<td width="50%">

### 💡 Technical Features
- **Real-time Progress** - WebSocket real-time processing status
- **Multi-user Support** - Session isolation, team collaboration support
- **Error Recovery** - Smart retry mechanism for network exceptions
- **Responsive Design** - Compatible with desktop and mobile devices

</td>
</tr>
</table>

---

## 📖 Usage Guide

### 1️⃣ Prepare PMID File

Create a text file with one PMID per line:
```
12345678
23456789
34567890
```

### 2️⃣ Configure API Keys

Visit the configuration page to set necessary API information:

| Configuration | Required | Description |
|---------------|----------|-------------|
| PubMed Email | ✅ Required | For PubMed API access |
| PubMed API Key | ✅ Required | [Get here](https://www.ncbi.nlm.nih.gov/account/) |
| Translation API Key | ⭕ Optional | OpenAI API key for abstract translation |

### 3️⃣ Choose Processing Mode

- **Basic Info Processing** - Quick retrieval of title, author, journal and other basic info
- **Smart Filtering** - Filter based on citation count and journal impact factor
- **Extended Processing** - Complete processing including abstract retrieval and AI translation

### 4️⃣ Download Results

After processing, the system generates Excel files containing:
- Literature basic information (title, author, journal, publication date)
- Citation statistics (citation count, relative citation index)
- Journal quality assessment (impact factor, journal ranking)
- Chinese translated abstracts (if translation enabled)
- PubMed links (clickable direct access)

---

## 🛠️ Tech Stack

<div align="center">

| Category | Technology |
|----------|------------|
| **Backend Framework** | Flask 3.1.0 + Flask-SocketIO |
| **Frontend UI** | Bootstrap 5 + JavaScript |
| **Data Processing** | Pandas + Biopython |
| **AI Translation** | OpenAI API |
| **Real-time Communication** | WebSocket |
| **Deployment** | Docker + Gunicorn |

</div>

---

## 🤝 Contributing

We welcome contributions of any kind!

1. Fork the project
2. Create a feature branch (`git checkout -b feature/AmazingFeature`)
3. Commit your changes (`git commit -m 'Add some AmazingFeature'`)
4. Push to the branch (`git push origin feature/AmazingFeature`)
5. Open a Pull Request

---

## 📄 License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

---

<div align="center">

**If this project helps you, please give it a ⭐ Star!**

[Report Issues](https://github.com/yourusername/PMIDBasedArticleSelector/issues) · [Feature Requests](https://github.com/yourusername/PMIDBasedArticleSelector/issues) · [Discussions](https://github.com/yourusername/PMIDBasedArticleSelector/discussions)

</div>