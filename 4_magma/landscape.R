library(networkD3)
library(jsonlite)
library(htmlwidgets)
library(webshot2)

setwd("F:/7_MAGMA/magma_gene")
dr_data <- fromJSON("DR_diseases.json", simplifyDataFrame = FALSE)
p <- radialNetwork(
  List = dr_data,
  fontSize = 12,
  fontFamily = "Times New Roman",     
  linkColour = "#ccc",           
  nodeColour = JS("function(d) { 
    if(d.data.color === 'transparent') return 'transparent';
    if(d.data.color === 'blue') return '#5D8CA8';
    if(d.data.color === 'orange') return '#FF7F50';
    return d.data.color; 
  }"),
  opacity = 1
)
p <- htmlwidgets::onRender(
  p,
  'function(el, x) {
    d3.selectAll("#" + el.id + " g.node circle")
    .attr("r", 5)
    .style("stroke", "#5D8CA8") ;
    d3.select("#" + el.id + " svg g")
      .attr("transform", "translate(350, 350) scale(0.8)");
  }'
)
saveWidget(p, "DR_pleiotropy_plot_from_file.html", selfcontained = TRUE)



