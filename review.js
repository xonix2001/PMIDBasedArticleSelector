'use strict'
const $ = id => document.getElementById(id)
const states = ['待筛', '纳入', '待定', '排除']
let papers = [], active = 0, tab = '全部', dirty = false, demo = false
const sample = ['睡眠与工作记忆的关系', '学生午睡时间与注意力', '睡眠质量与学习表现'].map((title,i)=>({
  title, pmid:String(i+1), journal:'示例期刊', year:'2026', note:'', state:'待筛',
  abstract:'这是虚构的交互示例，供练习筛选操作。\n\n试着根据“研究是否直接测量工作记忆”这一标准作出决定。可在下方输入理由，点击状态后继续阅读下一篇。'
}))

function parseNBIB(text) {
  const result = new Map()
  let row, field, duplicate = 0
  for(const line of text.replace(/^\uFEFF/,'').split(/\r?\n/)){
    const match = line.match(/^([A-Z0-9]{2,4})\s*-\s?(.*)$/)
    if(match){
      field = match[1]
      if(field==='PMID'){
        const id = match[2].trim()
        if(!/^[1-9]\d{0,8}$/.test(id)) throw Error('PMID 格式异常，请检查原文件')
        row = {pmid:id}
        if(result.has(id)) duplicate++
        else result.set(id,row)
      }
      if(row) row[field] = match[2].trim()
    } else if(row && field && /^\s+\S/.test(line)) row[field] += ' '+line.trim()
  }
  if(!result.size) throw Error('未找到 PMID，请选择 PubMed 的 Citation manager 导出文件')
  return {duplicate, rows:[...result.values()].map(r=>({
    pmid:r.pmid, title:r.TI || r.TT || '无标题', abstract:r.AB || '',
    journal:r.JT || r.TA || '', year:r.DP || '', note:'', state:'待筛'
  }))}
}

function restore(text){
  const data=JSON.parse(text)
  if(data.version!==1 || !Array.isArray(data.rows) || !data.rows.length ||
     data.rows.some(p=> !p || Object.keys(sample[0]).some(k=>typeof p[k]!=='string') ||
       !/^[1-9]\d{0,8}$/.test(p.pmid) || !states.includes(p.state) ||
       (p.state==='排除' && !p.note.trim())) ||
     new Set(data.rows.map(p=>p.pmid)).size!==data.rows.length) throw Error('无效的进度文件')
  return {rows:data.rows, demo:data.demo===true}
}

function start({rows, duplicate=0, demo:example=false}){
  papers=rows
  demo=example
  dirty=false
  active=Math.max(0,papers.findIndex(p=>p.state==='待筛'))
  $('intro').hidden=$('upload').hidden=true
  $('workspace').hidden=false
  $('title').textContent=demo?'示例课题 · 虚构数据':'文献初筛'
  $('info').textContent='共 '+rows.length+' 篇 · 本次去重 '+duplicate+' 条 · 点击状态记录决定，关闭前请保存进度'
  $('search').value=''
  tab='全部'
  render()
}
function add(parent,tag,label,cls=''){
  const el=document.createElement(tag)
  el.textContent=label
  el.className=cls
  parent.append(el)
  return el
}
function button(parent,label,fn,cls){
  const el=add(parent,'button',label,cls)
  el.onclick=fn
  return el
}
function render(){
  const search=$('search').value.trim().toLowerCase()
  const found=papers.map((p,i)=>i).filter(i=>{
    const p=papers[i]
    return [p.title,p.journal,p.pmid].join(' ').toLowerCase().includes(search)
  })
  $('progress').value=papers.filter(p=>p.state!=='待筛').length/papers.length
  $('tabs').replaceChildren()
  const matches=(i,t)=>t==='全部'||papers[i].state===t
  for(const t of ['全部',...states]){
    button($('tabs'),t+' '+found.filter(i=>matches(i,t)).length,()=>{tab=t;render()},t===tab?'active':'')
  }
  const visible=found.filter(i=>matches(i,tab))
  if(!visible.includes(active)) active=visible[0]
  const list=$('list'), detail=$('detail')
  list.replaceChildren()
  detail.replaceChildren()
  const page=Math.floor(visible.indexOf(active)/80)
  if(page>0) button(list,'上一页',()=>{active=visible[(page-1)*80];render()})
  for(const i of visible.slice(page*80,page*80+80)){
    const p=papers[i]
    const item=button(list,'',()=>{active=i;render()},i===active?'active':'')
    add(item,'small',p.state+'　'+p.year)
    add(item,'span',p.title)
  }
  if(visible.length>(page+1)*80) button(list,'下一页',()=>{active=visible[(page+1)*80];render()})
  const current=list.querySelector('.active')
  if(current) {
    const delta=current.getBoundingClientRect().top-list.getBoundingClientRect().top
    if(delta<0 || delta+current.clientHeight>list.clientHeight) list.scrollTop+=delta
  }
  const p=papers[active]
  if(!p) return add(detail,'p','没有符合条件的文献，可切换状态或清空搜索。')
  if(!demo){
    const link=add(detail,'a','PMID '+p.pmid+' ↗')
    link.href='https://pubmed.ncbi.nlm.nih.gov/'+p.pmid+'/'
    link.target='_blank'
    link.rel='noreferrer'
  }
  add(detail,'h2',p.title)
  add(detail,'div',p.journal+' · '+p.year,'muted')
  add(detail,'p',p.abstract || '文件中没有摘要，请查看原文。')
  const note=add(detail,'textarea','')
  note.placeholder='筛选理由或备注（排除时必填）'
  note.value=p.note
  note.oninput=()=>{dirty=true;p.note=note.value}
  const actions=add(detail,'div','','buttons')
  for(const state of ['纳入','待定','排除','待筛']){
    button(actions,(state===p.state?'✓ ':'')+state,()=>{
      if(state==='排除'&&!note.value.trim()){note.focus();return alert('请填写排除理由')}
      dirty=true
      p.state=state
      const at=visible.indexOf(active)
      active=visible.slice(at+1).concat(visible.slice(0,at)).find(i=>papers[i].state==='待筛') ?? active
      render()
    },state===p.state?'active':'')
  }
}

function download(name,content,type){
  const link=document.createElement('a')
  link.href=URL.createObjectURL(new Blob([content],{type}))
  link.download=name
  link.click()
  setTimeout(()=>URL.revokeObjectURL(link.href),30000)
}
$('open').onclick=()=>$('file').click()
$('file').onchange=async e=>{
  const file=e.target.files[0]
  e.target.value=''
  if(!file) return
  if(file.size>20*1024*1024) return alert('文件超过 20 MB，请从 PubMed 分批导出')
  try{
    const text=await file.text()
    start(file.name.toLowerCase().endsWith('.json')?restore(text):parseNBIB(text))
  }catch(err){alert('无法打开文件。'+err.message)}
}
$('demo').onclick=()=>start({rows:structuredClone(sample),demo:true})
$('search').oninput=render
$('save').onclick=()=>{
  if(papers.some(p=>p.state==='排除'&&!p.note.trim()))return alert('请补全排除理由')
  const text=JSON.stringify({version:1,demo,rows:papers})
  if(new Blob([text]).size>20*1024*1024)return alert('进度文件超过 20 MB，请导出 CSV 并分批处理')
  download('pmid-review.json',text,'application/json')
  dirty=false
}
$('csv').onclick=()=>{
  function quote(value){
    const clean=/^\s*[=+@-]/.test(value)?"'"+value:value
    return '"'+clean.replaceAll('"','""')+'"'
  }
  const lines=[[demo?'虚构示例编号':'PMID','决定','备注','标题','期刊','出版日期','摘要'],
    ...papers.map(p=>[p.pmid,p.state,p.note,p.title,p.journal,p.year,p.abstract])]
  download('pmid-review.csv','\ufeff'+lines.map(row=>row.map(quote).join(',')).join('\r\n'),'text/csv')
}
$('reset').onclick=()=>{
  if(dirty&&!confirm('尚未保存进度，确定放弃当前更改？'))return
  dirty=false
  location.reload()
}
window.onbeforeunload=e=>{if(dirty){e.preventDefault();e.returnValue=true}}
