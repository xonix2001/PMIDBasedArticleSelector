let fulltextPending=false
function fulltextControls(parent,task,count){
  const source=task.result.audit?.source||task.id
  const existing=historyJobs.find(j=>j.status==='done'&&j.spec.fulltext_from===source&&!j.spec.audit)
  const controls=el(parent,'div','','kg-fulltext kg-tools')
  if(existing){
    el(controls,'button','查看全文增强图谱 #'+existing.id).onclick=()=>run(()=>refresh(existing.id,true))
    el(controls,'small','摘要图谱 #'+source+' 已有全文增强版本。')
  }
  const warning=task.stale?'课题已有变化，请用当前课题重新构建证据图谱。':
    count>8?'本轮实证论文超过 8 篇，请缩小样本后重新构建图谱。':
    !count?'本轮没有实证结果可补充。':!model?'请先配置模型。':''
  const btn=el(controls,'button',existing?'重新检查开放全文':'用开放全文补充证据')
  btn.disabled=Boolean(warning||busy||fulltextPending)
  const note=el(controls,'small',warning||'将向 Europe PMC 查询 PMID、向 NCBI 获取正文，并把问题、摘要和 CC BY 或 CC0 正文选段发送至 '+model+'。本轮 '+count+' 篇实证论文（上限 8 篇），最多调用模型 '+(count+1)+' 次，可能产生费用。')
  btn.onclick=()=>run(async()=>{
    if(btn.disabled||fulltextPending)return
    btn.disabled=fulltextPending=true
    try{
      const result=await api('/research/jobs',{fulltext_from:source})
      note.textContent='任务 #'+result.id+' 已提交。'
      await refresh(result.id,true)
    }finally{
      fulltextPending=false
      btn.disabled=busy
    }
  })
}

function pmcLink(parent,paper){
  if(!/^PMC[0-9]+$/.test(paper.pmcid))return
  const a=el(parent,'a',paper.pmcid+' · Europe PMC ↗')
  a.href='https://europepmc.org/articles/'+paper.pmcid
  a.target='_blank'
  a.rel='noreferrer'
}

// Renders an immutable task snapshot. All paper and model text goes through textContent.
function renderKnowledge(box, task){
  const k=task.result.knowledge
  const audit=task.result.audit
  const {studies,hypotheses,fulltext}=k
  const sources=new Map(fulltext?.papers.map(p=>[p.pmid,p]))
  const empirical=studies.filter(p=>p.kind==='实证结果').length
  const fields=[
    ['question','研究问题'],['population','研究对象与样本'],['design','方法'],
    ['comparison','比较条件'],['result','主要结果'],['statistics','统计数据'],['limitations','局限']
  ]
  const root=el(box,'div','','knowledge')
  const meta=el(root,'div','','row')
  const info=el(meta,'small','提取与比较 · '+(k.served_model||k.model))
  if(!k.reused&&k.usage?.total_tokens)info.append(' · '+k.usage.total_tokens+' tokens')
  if(task.result.eligible!=null)info.append(' · 可用摘要 '+task.result.eligible+' 篇')
  if(k.reused)info.append(' · 复用任务 #'+k.reused)
  else if(k.reused_batches)info.append(' · 复用 '+k.reused_batches+' 批已验证字段')
  const actions=el(meta,'div','','kg-tools')
  if(fulltext){
    el(actions,'button','返回摘要图谱 #'+fulltext.source).onclick=()=>run(()=>refresh(fulltext.source,true))
  }
  const source=task.spec.evidence_from||(!fulltext&&k.source)
  if(source){
    el(actions,'button','查看原综述 #'+source).onclick=()=>run(()=>refresh(source,true))
  }
  const excel=el(actions,'a','导出证据 Excel ↓')
  excel.href=url('/research/jobs/'+task.id+'/evidence.xlsx')
  el(root,'h2',task.spec.question)
  const scope=fulltext?'依据本轮摘要与可用的开放正文选段整理。':'仅依据本轮摘要整理。'
  el(root,'small',scope+'关系与讨论由模型推断，请对照原句核实。未见差异不能证明两种条件等效。')

  function studySource(parent,paper){
    const line=el(parent,'div','','kg-provenance')
    const labels={included:'已选取正文',skipped:'已跳过',unavailable:'未获得正文',error:'处理失败'}
    el(line,'b',labels[paper.status]||'状态未知',paper.status==='error'?'alert':'')
    if(paper.included_paragraphs!=null&&paper.total_paragraphs!=null){
      el(line,'span','选取 '+paper.included_paragraphs+' / '+paper.total_paragraphs+' 段')
    }
    pmcLink(line,paper)
    if(paper.license)el(line,'small',paper.license)
    if(paper.reason)el(line,'span',paper.reason)
    if(paper.filled?.length){
      const labels=paper.filled.map(key=>fields.find(([k])=>k===key)?.[1]||key)
      el(line,'b','补齐 '+labels.join('、'))
    }
    if(paper.revised?.length){
      el(line,'span','重新提取 '+paper.revised.map(key=>fields.find(([k])=>k===key)?.[1]||key).join('、'))
    }
  }
  if(fulltext){
    const rows=fulltext.papers
    const count=rows.filter(p=>p.status==='included').length
    const filled=rows.reduce((total,p)=>total+(p.filled?.length||0),0)
    const panel=el(root,'section','','kg-fulltext')
    el(panel,'b','开放正文覆盖 '+count+' / '+empirical+' 篇实证研究 · 补齐 '+filled+' 项')
    if(fulltext.unchanged)el(panel,'div','本轮未补充正文依据，研究字段和讨论均沿用来源图谱。')
    const errors=rows.filter(p=>p.status==='error').length
    if(errors)el(panel,'div',errors+' 篇处理失败，展开查看原因。','alert')
    const sourceList=el(panel,'details','')
    el(sourceList,'summary','逐篇查看正文来源、许可和补齐项')
    for(const paper of rows){
      const row=el(sourceList,'div','','kg-coverage')
      const button=el(row,'button','PMID '+paper.pmid)
      button.onclick=()=>showStudy(paper.pmid,true)
      studySource(row,paper)
    }
  }else if(!task.spec.fulltext_from){
    fulltextControls(root,task,empirical)
  }

  function citations(parent,refs,group=false){
    if(group&&refs.length>3){
      parent=el(parent,'details','','kg-citations')
      el(parent,'summary','查看 '+refs.length+' 条引用原句')
    }
    for(const ref of refs){
      const e=k.evidence[ref]
      const detail=el(parent,'details','')
      const body=e.source==='pmc'
      const section=body&&e.section?' · '+e.section:''
      const where=(body?'正文':'摘要')+'第 '+e.paragraph+' 段'
      el(detail,'summary','PMID '+e.pmid+' · '+where+' · 句 '+ref.split(':').at(-1)+section,body?'kg-body-ref':'')

      detail.ontoggle=()=>{
        // Delay rendering full passages until a reader requests them.
        if(!detail.open||detail.childElementCount>1)return
        const chars=Array.from(e.context)
        const quote=el(detail,'blockquote',chars.slice(0,e.start).join(''))
        el(quote,'mark',e.quote)
        quote.append(chars.slice(e.end).join(''))
        const links=el(detail,'div','','kg-tools')
        if(body){
          pmcLink(links,e)
          if(e.license)el(links,'small',e.license)
        }
        link(links,e.pmid,'查看 PubMed 记录 ↗')
      }
    }
  }
  function statement(parent,label,value){
    const entry=el(parent,'div','','kg-entry')
    el(entry,'b',label)
    const body=el(entry,'div','')
    if(value){
      el(body,'div',value.text)
      citations(body,value.refs,true)
    }else{
      el(body,'small',fulltext?'本轮未提取到可定位的信息':'摘要中未提取到可定位的信息')
    }
  }

  // Keep every sampled study accessible, even those with no hypothesis links.
  const graph=el(root,'section','')
  const inspector=el(root,'section','','kg-inspector')
  const selector=el(el(inspector,'label','逐篇核对　'),'select','')
  const studyBody=el(inspector,'div','')
  for(const [i,paper] of studies.entries()){
    el(selector,'option',(i+1)+' · PMID '+paper.pmid+' · '+paper.kind).value=paper.pmid
  }
  selector.onchange=()=>showStudy(selector.value)
  function showStudy(id,jump=false){
    const paper=studies.find(p=>p.pmid===id)
    selector.value=id
    studyBody.replaceChildren()
    const line=el(studyBody,'div','','kg-tools')
    el(line,'b',paper.kind,paper.kind==='研究方案'?'alert':'')
    if(paper.year)el(line,'small',paper.year)
    link(line,id,'PMID '+id+' ↗')
    if(paper.flags)el(line,'small',paper.flags,'alert')
    el(studyBody,'h3',paper.title)
    if(paper.types)el(studyBody,'small',paper.types)
    const origin=sources.get(id)
    if(origin)studySource(studyBody,origin)
    if(paper.kind==='研究方案')el(studyBody,'p','研究方案说明计划开展的工作，不能据此认定已观察到效果。','alert')
    for(const [key,label] of fields){
      statement(studyBody,origin?.filled?.includes(key)?label+' · 正文补齐':label,paper.fields[key])
    }
    if(hypotheses.length){
      el(studyBody,'button','↑ 返回假设与研究').onclick=()=>graph.scrollIntoView({block:'start'})
    }
    if(jump)inspector.scrollIntoView({block:'start'})
  }
  if(studies.length)showStudy(studies[0].pmid)
  if(!hypotheses.length){
    el(graph,'p','本轮未提取到能跨论文对照的假设。可逐篇查看研究方法与结果。')
    return
  }

  const opinions=new Map(audit?.reviews.map(item=>[item.id,item]))
  const flagged=(audit?.reviews||[]).filter(r=>r.verdict!=='支持')
  if(audit){
    const summary=el(graph,'section','',flagged.length?'audit check':'audit')
    const reviewerName=audit.served_model||audit.model
    el(summary,'b',reviewerName+' · 已审查 '+audit.reviews.length+' 条对照讨论 · 建议复核 '+flagged.length+' 条')
    el(summary,'div','本次审查仅针对对照讨论及引用原句。假设本身、研究问题和逐篇提取字段仍需人工核实。')
    const controls=el(summary,'div','','actions')
    el(controls,'button','返回证据图谱 #'+audit.source).onclick=()=>run(()=>refresh(audit.source,true))
    for(const item of flagged){
      el(controls,'button','复核假设 '+item.id+' 的讨论').onclick=()=>inspect(item.id-1)
    }
    if(audit.usage?.total_tokens)el(controls,'small','审查耗用 '+audit.usage.total_tokens+' tokens')
    loopControls(summary,task)
  }else if(reviewer){
    auditControls(graph,task,true)
  }
  el(graph,'h3','假设与研究 · '+hypotheses.length+' 个假设')
  el(graph,'small','点列标题看假设，点关系看原句，点论文看研究详情。横线表示未建立关联，表格可滚动。')
  const layout=el(graph,'div','','kg-layout')
  const scroll=el(layout,'div','','kg-scroll')
  const table=el(scroll,'table','')
  table.setAttribute('aria-label','研究对各假设的证据关系')
  const head=el(el(table,'thead',''),'tr','')
  el(head,'th','论文').scope='col'
  const side=el(layout,'div','','kg-side')
  const headers=hypotheses.map((h,i)=>{
    const th=el(head,'th','')
    th.scope='col'
    const btn=el(th,'button','假设 '+(i+1))
    const check=flagged.some(r=>r.id===i+1)
    if(check){
      btn.dataset.check='true'
      btn.setAttribute('aria-label','假设 '+(i+1)+' · 讨论待复核')
    }
    btn.title=(check?'讨论待复核 · ':'')+h.text
    btn.onclick=()=>inspect(i)
    return btn
  })
  const tbody=el(table,'tbody','')
  const links=hypotheses.map(h=>new Map(h.links.map(item=>[item.pmid,item])))
  const entries=[]
  for(const p of studies){
    const row=el(tbody,'tr','')
    const name=el(row,'th','')
    name.scope='row'
    const paper=el(name,'button','')
    paper.title=p.title
    el(paper,'small',[p.year,'PMID '+p.pmid].filter(Boolean).join(' · '))
    if(p.kind!=='实证结果')el(paper,'small',p.kind+' · 不参与比较','alert')
    el(paper,'span',p.title)
    paper.onclick=()=>showStudy(p.pmid,true)
    links.forEach((byStudy,i)=>{
      const td=el(row,'td','')
      const item=byStudy.get(p.pmid)
      if(!item){
        td.textContent='—'
        return
      }
      const btn=el(td,'button',item.stance)
      btn.dataset.stance=item.stance
      btn.setAttribute('aria-label','PMID '+p.pmid+' · 假设 '+(i+1)+' · '+item.stance)
      btn.onclick=()=>inspect(i,p)
      entries.push({btn,i,p})
    })
  }
  function inspect(index,paper=null,jump=true){
    const h=hypotheses[index]
    headers.forEach((button,i)=>button.setAttribute('aria-pressed',String(index===i)))
    for(const item of entries){
      item.btn.setAttribute('aria-pressed',String(index===item.i&&item.p===paper))
    }
    side.replaceChildren()
    el(side,'small','假设 '+(index+1)+' · 关联 '+h.links.length+' 篇研究')
    el(side,'h3',h.text)
    if(paper){
      const item=links[index].get(paper.pmid)
      const panel=el(side,'div','','kg-source')
      el(panel,'b',item.stance+' · '+paper.title)
      citations(panel,item.refs)
      const first=panel.querySelector('details')
      if(first)first.open=true
      el(panel,'button','核对本研究的全部字段 ↓').onclick=()=>showStudy(paper.pmid,true)
    }
    statement(side,'对照讨论',h.discussion)
    const review=opinions.get(index+1)
    if(review){
      const opinion=el(side,'div','',review.verdict==='支持'?'audit':'audit check')
      el(opinion,'b','讨论审查 · '+review.verdict)
      el(opinion,'div',review.reason)
      if(review.revision){
        el(opinion,'b','修订建议')
        el(opinion,'div',review.revision)
      }
      el(opinion,'b','审查依据')
      citations(opinion,review.refs,true)
    }
    if(h.gap)statement(side,'待研究问题',h.gap)
    else el(side,'small','本假设未提出可定位依据的后续研究问题。')
    if(audit){
      const btn=headers[index].getBoundingClientRect()
      const left=head.firstChild.getBoundingClientRect().right
      const right=scroll.getBoundingClientRect().right
      if(btn.left<left)scroll.scrollLeft+=btn.left-left-5
      if(btn.right>right)scroll.scrollLeft+=btn.right-right+5
    }
    if(jump&&window.matchMedia('(max-width: 880px)').matches&&side.getBoundingClientRect().top>innerHeight*.68){
      side.scrollIntoView({block:'start'})
    }
  }
  inspect((flagged[0]?.id||1)-1,null,false)
}
