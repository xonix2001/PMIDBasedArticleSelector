const $=id=>document.getElementById(id)
const params=new URLSearchParams(location.search)
const project=params.get('project')||'默认课题'
const url=path=>path+'?project='+encodeURIComponent(project)
let peer,historyJobs,watch,job,view='综述',timer,model,reviewer,reviewers,busy,flaggedOnly=false
$('name').textContent=project
$('back').href=url('/')
function el(parent,tag,text,cls=''){
  const node=document.createElement(tag)
  node.textContent=text
  node.className=cls
  parent.append(node)
  return node
}
function link(parent,id,title){
  const a=el(parent,'a',title||'PMID '+id)
  a.href='https://pubmed.ncbi.nlm.nih.gov/'+id+'/'
  a.target='_blank'
  a.rel='noreferrer'
  return a
}
async function api(path,body){
  const res=await fetch(url(path),body?{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(body)}:{})
  if(!res.ok)throw Error((await res.json().catch(()=>({}))).error||'请求失败')
  return res.json()
}
async function run(fn){
  try{await fn()}catch(e){$('status').textContent=e.message}
}
function spec(ai){
  return {ai,question:$('question').value,query:$('query').value,limit:Number($('limit').value)}
}
function jobLabel(spec){
  if(spec.loop_from)return '补检与复审 · 初审 #'+spec.loop_from
  if(spec.audit&&spec.fulltext_from)return '讨论审查 · 全文图谱 #'+spec.audit+' '+(spec.reviewer||'')
  if(spec.fulltext_from)return '全文增强 · 摘要图谱 #'+spec.fulltext_from
  if(spec.audit&&spec.evidence)return '讨论审查 · 图谱 #'+spec.audit+' '+(spec.reviewer||'')
  if(spec.evidence_from)return '证据图谱 · 来自 #'+spec.evidence_from+' · '+spec.model
  if(spec.evidence)return '证据图谱'
  if(spec.audit)return '审稿 #'+spec.audit+' '+(spec.reviewer||'')
  return spec.ai?'综述':'文献脉络'
}
let loopPending=false
function loopControls(parent,task){
  if(task.spec.loop_from||task.result.loop||!task.result.audit?.flagged)return
  const controls=el(parent,'div','','loop-controls')
  const prior=historyJobs.find(x=>x.spec.loop_from===task.id&&x.status==='done')
  if(prior){
    el(controls,'button','查看补检与复审 #'+prior.id).onclick=()=>run(()=>refresh(prior.id,true))
  }
  const btn=el(controls,'button',prior?'重新补检与复审':'自动补检与复审',prior?'':'primary')
  const note=el(controls,'small','只运行一轮，处理最多 3 条初审意见。核对同段邻句并向 PubMed 补检，最多读 6 篇新摘要、调用模型 3 次。完稿时将引用编号发至相关文献接口核验。每次提交可能收费。')
  btn.disabled=task.stale||busy||!model||loopPending
  btn.onclick=()=>run(async()=>{
    if(btn.disabled||loopPending)return
    btn.disabled=loopPending=true
    try{
      const result=await api('/research/jobs',{loop_from:task.id})
      note.textContent='已提交任务 #'+result.id
      await refresh(result.id,true)
    }finally{
      loopPending=false
      btn.disabled=busy||!model
    }
  })
}

function loopSummary(box,loop){
  const panel=el(box,'section','','loop-summary')
  const head=el(panel,'div','','row')
  el(head,'b','补检与复审 · 第 1 轮')
  el(head,'a','下载离线复审报告 ↓').href=url('/research/jobs/'+job.id+'/cycle.html')
  el(head,'button','返回初审 #'+loop.source).onclick=()=>run(()=>refresh(loop.source,true))
  const cited=new Set(loop.cited_new)
  el(panel,'div','处理初审意见 '+loop.items.length+' 条 · PubMed 命中 '+loop.total+' 篇 · 新读摘要 '+loop.candidates.length+' 篇 · 新增引用 '+cited.size+' 篇 · 模型调用 '+loop.calls.length+' 次')
  if(loop.nearby_count!=null){
    const citedAdjacent=new Set(loop.items.flatMap(i=>i.nearby_refs||[]))
    el(panel,'div','原论文补读同段邻句 '+loop.nearby_count+' 条 · 引用其中 '+citedAdjacent.size+' 条')
  }
  if(loop.verification){
    const check=loop.verification
    const ok=check.all_matched&&!Object.keys(check.publication_flags||{}).length
    const msg=check.error||('完稿时联网匹配 '+(check.counts.match||0)+' / '+Object.keys(check.refs).length+' 条引文'+(ok?'':' · 请在复核页检查来源与出版提示'))
    el(panel,'b',msg,ok?'':'alert')
  }
  if(loop.query)el(panel,'div','检索式　'+loop.query,'loop-query')
  if(loop.initial_query&&loop.initial_query!==loop.query){
    const q=el(panel,'details','')
    el(q,'summary','初次检索未成功，已简化检索式')
    el(q,'div',loop.initial_query,'loop-query')
  }
  if(loop.candidates.length){
    const links=el(panel,'details','')
    el(links,'summary','查看已读摘要与新增引用')
    for(const id of loop.candidates){
      const row=el(links,'p','')
      el(row,'b',cited.has(id)?'已引用　':'已读未引用　')
      link(row,id,['PMID '+id,loop.candidate_titles?.[id]].filter(Boolean).join(' · '))
    }
  }
  el(panel,'b','停止原因　'+loop.stop)
  el(panel,'small','下方对照初审原文与本轮建议，修订内容尚需人工复核。')
}

function auditControls(parent,task,discussion){
  const controls=el(parent,'div','','actions')
  const chooser=el(controls,'select','')
  chooser.setAttribute('aria-label',discussion?'讨论审查模型':'审稿模型')
  for(const name of reviewers)el(chooser,'option',name)
  const btn=el(controls,'button',discussion?'审查讨论':'逐条审稿','primary')
  btn.disabled=busy||!reviewer
  btn.onclick=()=>run(async()=>{
    btn.disabled=true
    try{
      const result=await api('/research/jobs',{audit:task.id,reviewer:chooser.value})
      await refresh(result.id,true)
    }finally{btn.disabled=busy||!reviewer}
  })
  el(controls,'small',discussion
    ? '仅审查对照讨论及其引用，假设与逐篇字段仍需人工核实。单独调用一次所选模型，可能产生费用。'
    : '将原稿结论和引用段落发送至所选模型，单独调用一次。')
}
async function submit(ai, evidence=false){
  if(ai&&!$('question').value.trim())throw Error('请先填写研究问题')
  const body=spec(ai)
  if(evidence)body.evidence=true
  const r=await api('/research/jobs',body)
  await refresh(r.id)
}
$('map').onclick=()=>run(()=>submit(false))
$('generate').onclick=()=>run(()=>submit(true))
$('extract').onclick=()=>run(async()=>{
  $('extract').disabled=true
  try{await submit(true,true)}finally{$('extract').disabled=busy||!model}
})
$('watch').onclick=()=>run(async()=>{
  const body={...spec(false),enabled:!watch}
  await api('/research/watch',body)
  await refresh(job?.id)
})
$('versions').onchange=()=>run(()=>refresh(Number($('versions').value),true))
async function refresh(id,fill=false,poll=false){
  clearTimeout(timer)
  const data=await api('/research/jobs')
  model=data.model;watch=data.watch;reviewer=data.reviewer;reviewers=data.reviewers||[reviewer]
  $('model').textContent=model?'生成综述或证据图谱将向 '+model+' 发送研究问题、所选标题及摘要，可能产生费用。证据图谱每 8 篇提取一次，跨研究比较最多加一次。':'当前未启用模型，仍可生成图谱和初筛队列。'
  $('watch').textContent=watch?'停止监测':'每日监测'
  $('schedule').textContent=watch?'下次 '+new Date(watch.due*1000).toLocaleString()+' · '+jobLabel(watch.spec)+' · '+watch.spec.query:'每天刷新检索并标记待复核结论，不调用模型。'
  historyJobs=data.jobs
  peer=null
  $('versions').replaceChildren()
  for(const x of data.jobs)el($('versions'),'option','#'+x.id+' · '+jobLabel(x.spec)+' · '+new Date(x.created).toLocaleString()+' · '+x.status).value=x.id
  busy=data.jobs.some(x=>['queued','running'].includes(x.status))
  $('map').disabled=busy
  $('generate').disabled=busy||!model
  $('extract').disabled=busy||!model
  if(!data.jobs.length){
    $('status').textContent='先更新文献脉络，或填写问题生成综述、构建证据图谱。'
    return
  }
  id=id||data.jobs[0].id
  $('versions').value=id
  const previous=job
  job=await api('/research/jobs/'+id)
  if(fill)for(const k of ['question','query','limit'])$(k).value=job.spec[k]??(k==='limit'?8:'')
  $('report').hidden=!job.result
  const progress=job.status==='queued'?'排队中':job.status==='running'?'正在处理':''
  $('status').textContent=job.error||(job.stale?'当前课题已变化，下方为历史快照。':progress?'#'+id+' '+jobLabel(job.spec)+' · '+progress+'，可离开页面后从历史记录查看。':busy?'课题有任务处理中。':'')
  if(busy)timer=setTimeout(()=>run(()=>refresh(id,false,true)),2500)
  // An unrelated job can finish while the reader is verifying this snapshot.
  if(poll&&job.status==='done'&&previous?.id===job.id&&previous.status==='done'&&view==='复核')return
  if(!job.result){
    const source=job.spec.loop_from||job.spec.audit||job.spec.fulltext_from||job.spec.evidence_from
    if(job.error&&source){
      const graphSource=job.spec.fulltext_from||(job.spec.audit&&job.spec.evidence)
      const label=job.spec.loop_from?'返回初审 #':graphSource?'返回证据图谱 #':'返回原稿 #'
      el($('status'),'button',label+source).onclick=()=>run(()=>refresh(source,true))
    }
    return
  }
  const d=job.result
  if(id!==Number(new URLSearchParams(location.search).get('job'))){
    history.replaceState(null,'',url('/static/research.html')+'&job='+id)
  }
  $('download').href=url('/research/jobs/'+id)
  $('stats').replaceChildren()
  const k=d.knowledge
  const stats=d.loop
    ? [['初审待复核',d.loop.items.length],['补检命中',d.loop.total],['新读摘要',d.loop.candidates.length],['仍需复核',d.audit?.flagged??'—']]
    : k
    ? [['课题文献',d.graph.nodes.length],['本轮研究',k.studies.length],['待检验假设',k.hypotheses.length],['证据原句',Object.keys(k.evidence).length]]
    : [['课题文献',d.graph.nodes.length],['新增',d.added.length],['元数据或决定变化',d.changed.length],['待复核结论',d.alerts.length]]
  for(const [name,n] of stats){
    el(el($('stats'),'div',name),'b',n)
  }
  flaggedOnly=false
  view=k?'证据图谱':d.loop||d.claims?'综述':d.alerts.length?'复核':'脉络'
  render()
}
function render(){
  const d=job.result,g=d.graph,box=$('content')
  box.replaceChildren()
  $('tabs').replaceChildren()
  const firstTab=d.knowledge?'证据图谱':'综述'
  const tabs=d.loop?[firstTab,'复核']:[firstTab,'脉络','主动学习','复核']
  for(const name of tabs){
    const label=name===firstTab&&d.loop?'补检与复审':name===firstTab&&d.knowledge?.fulltext?'全文增强图谱':name
    const b=el($('tabs'),'button',label,view===name?'active':'')
    b.onclick=()=>{view=name;render()}
  }
  if(d.retrieval&&!d.loop){
    const r=d.retrieval
    el(box,'small','PubMed 命中 '+r.total+' · 请求 '+r.requested+' · 未返回 '+r.missing.length+(r.total>r.requested?' · 仅覆盖部分结果':''),r.missing.length||r.total>r.requested?'alert':'')
  }
  const nodes=new Map(g?.nodes?.map(n=>[n.pmid,n]))
  if(view==='证据图谱')return renderKnowledge(box,job)
  if(view==='综述'){
    if(!d.claims&&!d.loop)return el(box,'p','这次只生成了图谱。选择历史综述或点击「生成 AI 综述」。')
    el(box,'h2',job.spec.question)
    if(d.loop)loopSummary(box,d.loop)
    else el(box,'small',d.model+' · 可用摘要 '+d.eligible+' 篇 · 送审 '+d.sample.length+' 篇 · 引用 '+new Set(Object.values(d.evidence).map(e=>e.pmid)).size+' 篇'+(d.reused?' · 复用 #'+d.reused:''))
    if(!d.loop)el(box,'p','原句位置已核对，结论的含义与适用范围仍需复核。','alert')
    if(!d.claims?.length)el(box,'p','本次没有生成可定位的结论。')
    if(d.loop&&!d.claims?.length)return
    if(!d.loop&&!job.spec.loop_from&&job.spec.ai&&!job.spec.audit&&!job.spec.evidence_from&&d.sample?.length){
      const controls=el(box,'div','','actions')
      const extract=el(controls,'button','从本稿构建证据图谱')
      extract.disabled=busy||!model
      extract.onclick=()=>run(async()=>{
        extract.disabled=true
        try{
          const r=await api('/research/jobs',{evidence_from:job.id})
          await refresh(r.id,true)
        }finally{extract.disabled=busy||!model}
      })
      el(controls,'small',model?'使用本稿的 '+d.sample.length+' 篇样本，最多调用 '+model+' '+(Math.ceil(d.sample.length/8)+Number(d.sample.length>1))+' 次，可能产生费用。':'请先配置模型。')
    }
    const audit=d.audit
    if(audit){
      const summary=el(box,'section','','audit')
      const name=audit.served_model&&audit.served_model!==audit.model?audit.model+' → '+audit.served_model:audit.model
      el(summary,'b',name+' · 已审 '+audit.reviews.length+' 条 · 建议复核 '+audit.flagged+' 条')
      el(summary,'p','审稿模型仅核对结论、引用原句与所在段落。判定和改写建议均需人工确认，原稿保持不变。')
      const controls=el(summary,'div','','actions')
      if(audit.flagged||peer?.result.audit.flagged){
        el(controls,'button',flaggedOnly?'显示全部':'仅看需复核项').onclick=()=>{flaggedOnly=!flaggedOnly;render()}
      }
      if(!d.loop)el(controls,'button','返回原稿 #'+audit.source).onclick=()=>run(()=>refresh(audit.source,true))
      const peers=d.loop?[]:historyJobs.filter(x=>!x.spec.loop_from&&x.id!==job.id && x.spec.audit===audit.source && x.status==='done')
      if(peers.length){
        const choose=el(controls,'select','')
        choose.setAttribute('aria-label','对照审稿版本')
        el(choose,'option','对照另一份审稿').value=''
        for(const x of peers)el(choose,'option','#'+x.id+' '+(x.spec.reviewer||'')).value=x.id
        choose.value=peer?.id||''
        choose.onchange=()=>run(async()=>{
          const current=job.id
          const other=choose.value?await api('/research/jobs/'+choose.value):null
          if(current!==job.id)return
          peer=other
          flaggedOnly=false
          render()
        })
        if(peer){
          const other=peer.result.audit
          const count=other.reviews.filter((r,i)=>r.verdict!==audit.reviews[i].verdict).length
          el(summary,'b','与 #'+peer.id+' '+(other.served_model||other.model)+' 有 '+count+' 条判定不同')
        }
      }
      if(audit.usage?.total_tokens)el(controls,'small','本次审稿 '+audit.usage.total_tokens+' tokens')
      loopControls(summary,job)
    }else if(!d.loop&&d.claims.length&&reviewer){
      auditControls(box,job,false)
    }
    for(const [index,claim] of d.claims.entries()){
      const verdict=audit?.reviews[index]
      const second=peer?.result.audit.reviews[index]
      if(verdict&&flaggedOnly&&verdict.verdict==='支持'&&(!second||second.verdict==='支持'))continue
      const row=el(box,'article','')
      el(row,'b',(index+1)+' · '+claim.kind)
      const initial=d.loop?.items[index]
      if(initial){
        const comparison=el(row,'div','','loop-pair')
        const old=el(comparison,'div','')
        el(old,'b','初审原文 · 第 '+initial.id+' 条')
        el(old,'p',initial.original)
        el(old,'small','初审意见　'+initial.reason)
        const current=el(comparison,'div','')
        el(current,'b','本轮修订')
        el(current,'p',claim.text)
      }else el(row,'p',claim.text)
      if(second&&second.verdict!==verdict.verdict)el(row,'strong','两次审稿判定不同','alert')
      for(const [review,version] of [[verdict,job],[second,peer]]){
        if(!review)continue
        const opinion=el(row,'div','',review.verdict==='支持'?'audit':'audit check')
        el(opinion,'b',(peer?'#'+version.id+' · ':'')+review.verdict)
        el(opinion,'div',review.reason)
        if(review.revision){
          el(opinion,'b','修订建议')
          el(opinion,'div',review.revision)
        }
      }
      for(const ref of claim.refs){
        const e=d.evidence[ref],section=el(row,'details','')
        const cited=peer?[[verdict,job],[second,peer]].filter(([v])=>v.refs.includes(ref)).map(([,x])=>'#'+x.id).join(' '):''
        const body=e.source==='pmc'
        const where=(body?'正文':'摘要')+'第 '+e.paragraph+' 段 · 句 '+ref.split(':').at(-1)
        const title=[body&&e.section,e.title].filter(Boolean).join(' · ')
        const label=initial?.nearby_refs?.includes(ref)?'同段补引 · ':initial?.new_refs?.includes(ref)?'新论文 · ':initial?.original_refs?.includes(ref)?'原始引文 · ':''
        el(section,'summary',label+(cited?cited+' 依据 · ':!peer&&verdict?.refs.includes(ref)?'审稿依据 · ':'')+'PMID '+e.pmid+' · '+where+' · '+title,body?'kg-body-ref':'')
        const quote=el(section,'blockquote',Array.from(e.context).slice(0,e.start).join(''))
        el(quote,'mark',e.quote)
        quote.append(Array.from(e.context).slice(e.end).join(''))
        const links=el(section,'div','','kg-tools')
        if(body){
          pmcLink(links,e)
          if(e.license)el(links,'small',e.license)
        }
        link(links,e.pmid,'核对 PubMed ↗')
      }
    }
  }else if(view==='主动学习'){
    el(box,'h2',g.trained?'基于本课题已筛结果排序':'冷启动 · 问题匹配和主题探索')
    el(box,'p','纳入和排除各至少 2 篇后启用偏好模型。每次更新图谱时重新训练，分数只用于排序。')
    for(const q of g.queue){
      const row=el(box,'article','')
      el(row,'small',q.reason+' · '+nodes.get(q.pmid).year+'　')
      const a=el(row,'a',nodes.get(q.pmid).title)
      a.href=url('/')+'&pmid='+q.pmid+'&queue='+job.id
    }
  }else if(view==='复核'){
    verifyControls(box,job)
    if(d.loop)return
    el(box,'h2','证据更新')
    if(d.baseline)el(box,'button','查看基准版本 #'+d.baseline).onclick=()=>run(()=>refresh(d.baseline,true))
    if(!d.alerts.length)el(box,'p','没有触发来源变更或关联新文献的提示。未触发也不能排除存在新证据。')
    for(const a of d.alerts){
      const row=el(box,'article',a.text)
      for(const k of a.missing||[])link(el(row,'div','原证据未返回，请核实 · ','alert'),k)
      for(const k of a.changed)link(el(row,'div','来源或筛选决定已变 · '),k)
      for(const k of a.related)link(el(row,'div','新增引用或相似文献 · '),k,nodes.get(k).title)
    }
    if(d.previous)for(const k of [...d.changed,...d.added])link(el(box,'p',k+' · '),k,nodes.get(k).title)
  }else graph(box,g,nodes)
}
function graph(box,g,nodes){
  el(box,'h2','研究脉络')
  el(box,'small','横轴按年份从左到右，纵轴为主题。实线代表课题内引用，虚线代表文本相似。点击节点查看关联文献。')
  const wrap=el(box,'div','','plot')
  const svg=document.createElementNS('http://www.w3.org/2000/svg','svg')
  wrap.append(svg)
  const height=g.topics.length*52+58
  svg.setAttribute('viewBox','0 0 980 '+height)
  function draw(tag,attrs,text=''){
    const n=document.createElementNS(svg.namespaceURI,tag)
    for(const k in attrs)n.setAttribute(k,attrs[k])
    n.textContent=text;svg.append(n);return n
  }
  const years=[...new Set(g.nodes.map(n=>n.year||'未知'))]
  const pos={},seen={}
  g.topics.forEach((t,i)=>draw('text',{x:10,y:54+i*52,fill:'#395d58','font-size':15},(i+1)+' · '+t.split(' · ').slice(0,2).join(' · ').slice(0,25)))
  const width=730/years.length
  years.forEach((y,i)=>{if(i%Math.ceil(years.length/12)===0)draw('text',{x:225+(i+.5)*width,y:20,'text-anchor':'middle'},y)})
  for(const n of g.nodes){
    const year=n.year||'未知',key=n.topic+'-'+year
    const i=seen[key]||0;seen[key]=i+1
    pos[n.pmid]=[225+width*(years.indexOf(year)+.5+(i?((i*.618)%1-.5)*.94:0)),49+n.topic*52+(i?((i*.37)%1-.5)*35:0)]
  }
  for(const e of g.edges){
    const [x1,y1]=pos[e.source],[x2,y2]=pos[e.target]
    draw('line',{x1,y1,x2,y2,stroke:e.kind==='citation'?'#218471':'#9fb5ac','stroke-dasharray':e.kind==='citation'?'none':'4 4',opacity:.55})
  }
  const contrasts=job.result.contrasts||job.result.claims?.filter(c=>c.kind==='分歧').map(c=>({pmids:[...new Set(c.refs.map(ref=>job.result.evidence[ref].pmid))]}))||[]
  for(const c of contrasts){
    for(const id of c.pmids){
      const [cx,cy]=pos[id]
      draw('circle',{cx,cy,r:11,fill:'none',class:'contrast','pointer-events':'none'})
    }
  }
  if(contrasts.length)el(box,'small','橙色外圈标记参与结果差异讨论的文章，详见综述。')
  const focus=el(box,'div','','');focus.id='focus'
  function select(n){
    focus.replaceChildren()
    link(focus,n.pmid,n.title)
    el(focus,'small',n.year+' · '+g.topics[n.topic]+' · '+n.flags)
    for(const e of g.edges.filter(e=>e.source===n.pmid||e.target===n.pmid)){
      const other=e.source===n.pmid?e.target:e.source
      link(focus,other,(e.kind==='similarity'?'相似':other===e.target?'引用':'被引')+' · '+nodes.get(other).title)
    }
  }
  for(const n of g.nodes){
    const [cx,cy]=pos[n.pmid]
    const c=draw('circle',{cx,cy,r:5+Math.min(5,n.inbound),fill:['#147567','#ab6416','#5f67ad','#3781a3'][n.topic%4]})
    c.onclick=()=>select(n)
    const tooltip=document.createElementNS(svg.namespaceURI,'title')
    tooltip.textContent=n.title
    c.append(tooltip)
  }
  if(g.nodes.length)select(g.nodes[0])
  el(box,'h2','共同参考文献')
  el(box,'small','按本课题中引用它的论文数排列，仅统计 PubMed 提供的参考 PMID。高频条目可作为追溯起点。')
  for(const f of g.foundations)link(el(box,'div',f.count+' 篇引用 · '),f.pmid,nodes.get(f.pmid)?.title)
  for(const [i,t] of g.topics.entries()){
    const section=el(box,'details','')
    el(section,'summary',(i+1)+' · '+t)
    for(const n of g.nodes.filter(n=>n.topic===i)){
      const b=el(el(section,'p',n.year+'　'),'button',n.title)
      b.onclick=()=>{select(n);focus.scrollIntoView()}
    }
  }
}
// Re-fetch only on request. Results are scoped to the selected immutable job.
const checks=new Map()
function verifyControls(box,task){
  const data=task.result
  const bank=(data.knowledge||data).evidence
  if(!bank||!Object.keys(bank).length)return
  const names={
    record_missing:'PubMed 未返回记录',retracted:'有撤稿标记',body_unavailable:'正文无法核验',
    anchor_missing:'未定位原句',quote_changed:'原句文字有变化',context_changed:'位置、上下文或许可有变化',
    source_changed:'来源指纹或标题有变化'
  }
  const panel=el(box,'section','')
  el(panel,'h2','重新核对引用原句')
  const actions=el(panel,'div','','kg-tools')
  const button=el(actions,'button','联网核验原句')
  el(actions,'small','将编号发送至 PubMed，正文引用还会查询 Europe PMC 和 PMC。无需调用模型，不修改课题。')
  const status=el(panel,'div','')
  status.setAttribute('role','status')
  function show(result){
    status.replaceChildren()
    const warnings=Object.entries(result.publication_flags)
    const count=Object.keys(result.refs).length
    const matched=result.counts.match||0
    const summary=el(status,'div','',result.all_matched&&!warnings.length?'audit':'audit check')
    el(summary,'b',matched+' / '+count+' 条原句与当前来源一致 · '+result.cited_papers+' 篇论文')
    el(summary,'div','其中正文 '+result.body_quotes+' 条 · '+new Date(result.checked_at).toLocaleString())
    el(summary,'div','仅比对原句、位置、上下文及来源信息。引文能否支持结论仍需审阅。')
    for(const [pmid,flags] of warnings)link(el(summary,'p',flags+' · '),pmid)
    for(const [ref,item] of Object.entries(result.refs)){
      if(item.status==='match')continue
      const entry=el(summary,'details','')
      el(entry,'summary',ref+' · '+(names[item.status]||item.status))
      el(entry,'blockquote',bank[ref].quote)
      el(entry,'p','引用位置　'+item.uses.join(' · '))
      link(entry,bank[ref].pmid)
      if(bank[ref].pmcid)pmcLink(entry,bank[ref])
    }
    const save=el(summary,'button','下载核验记录 JSON ↓')
    save.onclick=()=>{
      const a=document.createElement('a')
      a.href=URL.createObjectURL(new Blob([JSON.stringify(result)],{type:'application/json'}))
      a.download='source-check-'+task.id+'.json'
      a.click()
      setTimeout(()=>URL.revokeObjectURL(a.href),10000)
    }
  }
  if(checks.has(task.id))show(checks.get(task.id))
  else if(data.loop?.verification?.refs)show(data.loop.verification)
  button.onclick=async()=>{
    button.disabled=true
    checks.delete(task.id)
    status.textContent='正在获取公开记录并核对引用…'
    try{
      const result=await api('/research/jobs/'+task.id+'/verify',{})
      checks.set(task.id,result)
      show(result)
    }catch(error){status.textContent=error.message}
    finally{button.disabled=false}
  }
}

run(()=>refresh(Number(params.get('job')),true))
