##
##
##    MULTIQUANT CONVERTER
##   
##    This simple app reads Multiquant - Exports 
##    and converts the long list into tables 
##    with one Excel sheet per readout
##
##    Author: Matthias Pietzke -  matthias.pietzke@gmail.com


library(shiny)
library(shinythemes)
library(shinyWidgets)
library(tidyverse)
library(openxlsx)
library(readxl)



# Define UI for the application 
ui <- fluidPage(theme = shinytheme("cerulean"),
   titlePanel("MultiQuant Converter v0.2"),
   fluidPage(
      column(width = 9, offset = 1,
             # introduction
      fluidRow(h3("This application reads a MultiQuant export and converts this into a data matrix for further use. 
                   The input should be an Exel-file and can contain multiple reports of the same experiment in different sheets - 
                   they will be merged together into a single Excel-file with each readout exported into an individual sheet."),
               h3("Please note:  This app isn't written fully errorsave and may fail at some points. 
                   Just let me know your troubles and we can try to fix it.")), # fluidrow
      br(), br(), 

      wellPanel(
        materialSwitch("OnlyTrans1", 
                       label = "Keep only the first transition, skip the others?",
                       value = FALSE, inline = FALSE, 
                       status = "primary", right = TRUE),
        fileInput("FileIn", "Please upload your file here!",
                  accept = c(".xlsx", ".xls"),
                  width = '50%'),
      br(), 
      downloadButton("Results_File", label = "Results")
        
      ) # wellPanel
      ) # column
    ) # fluidpage
  ) # UI

# Define server logic required to draw a histogram
server <- function(input, output) {
  
  Infile = reactive({
    req(input$FileIn)
    print("file found, start converting")
    Sheets_In = readxl::excel_sheets(input$FileIn$datapath)
    
    # read in all sheets combine to a single file
    for (Sheet_Sel in seq_along(Sheets_In)) {
      print(paste0("Importing ", Sheets_In[Sheet_Sel]))
      
      # read in every sheet
      Sheet_In = read_excel(input$FileIn$datapath,
                            sheet = Sheets_In[Sheet_Sel],
                            na = "N/A")
      if(Sheet_Sel == 1) {
        Combined_Sheets = Sheet_In
      } else Combined_Sheets = bind_rows(Combined_Sheets, Sheet_In)
    }
    
    # Make nicer
    Metabolites_Table = Combined_Sheets %>% 
      # extract the method
      mutate(Method = case_when(
        str_detect(`Sample Name`, "Hilic") ~ "HILIC",
        str_detect(`Sample Name`, "C18") ~ "C18")) %>% 
      # shorten sample names
      mutate(`Sample Name` = str_remove(`Sample Name`, "C18_PosNeg_"),
             `Sample Name` = str_remove(`Sample Name`, "Hilic_ACN_35_PosNeg_"),
             `Sample Name` = str_remove(`Sample Name`, "Hilic_ACN_35_Pos_"),
             `Sample Name` = str_remove(`Sample Name`, "Hilic_ACN_35_Neg_"),
             `Sample Name` = str_remove(`Sample Name`, "Hilic_ACN_35_"),
             `Sample Name` = str_replace_all(`Sample Name`, "_", " ")
      ) %>% 
      
      # make nicer column names
      rename(Sample = "Sample Name",
             # Name = `Component Name`,
             RT = `Retention Time`,
             "S/N" = `Signal / Noise`) %>% 
      # Extract numbers from Samples for a better alphanumeric sorting
      extract(Sample, c("SampleGroup", "Rep"),
              "(\\D*)(\\d+$)",
              remove = FALSE, convert = TRUE) %>% 
      # identify Compound from Component name for grouping
      mutate("Compound" = str_remove(`Component Name`, " \\(.*")) %>% 
      # add transition information
      group_by(Sample, Compound) %>% 
      mutate(Transition = 1:n()) %>% 
      ungroup()  %>% 
      arrange(Compound, Transition, SampleGroup, Rep, Sample) %>% 
      filter(!is.na(Area))
    
    # remove the other transitions when not wanted
    if (input$OnlyTrans1 == TRUE) {
      Metabolites_Table = filter(Metabolites_Table, Transition == 1)
    }
    
    print("Done converting!")
    
    return(Metabolites_Table)
    
  })

  # Initialise reactive Val for switching on the download button
  Results_Done = reactiveVal(0)
  
  Results = reactive({
    req(Infile())
    Results_Done(0) 
    
    print("Aggreagating Results")
    ## Prepare Tables 
    Metabolites_Table = Infile() 
    
    Table_Area = Metabolites_Table %>% 
      pivot_wider(id_cols = c("Method", `Component Name`, "Compound", "Transition"),
                  names_from = "Sample",
                  values_from = "Area")
    
    Table_Height = Metabolites_Table %>% 
      pivot_wider(id_cols = c("Method", `Component Name`, "Compound", "Transition"),
                  names_from = "Sample",
                  values_from = "Height")
    
    Table_RT = Metabolites_Table %>% 
      pivot_wider(id_cols = c("Method", `Component Name`, "Compound", "Transition"),
                  names_from = "Sample",
                  values_from = "RT")
    
    Table_SN = Metabolites_Table %>% 
      pivot_wider(id_cols = c("Method", `Component Name`, "Compound", "Transition"),
                  names_from = "Sample",
                  values_from = "S/N")
    
    Table_Width = Metabolites_Table %>% 
      pivot_wider(id_cols = c("Method", `Component Name`, "Compound", "Transition"),
                  names_from = "Sample",
                  values_from = "Width at 50%")
    

    ### Create Excel file
    print("Write Excel File")
    # define style for header
    HeaderStyle = createStyle(fontColour = "#000000", fontSize = 12, 
                              halign = "center", valign = "bottom", 
                              textDecoration = "Bold", border = "Bottom",
                              borderStyle = getOption("openxlsx.borderStyle", "medium"),
                              wrapText = FALSE,
                              textRotation = 90
    )
    # define style for header
    HeaderStyle_horizontal = createStyle(fontColour = "#000000", fontSize = 12, 
                                         halign = "center", valign = "bottom", 
                                         textDecoration = "Bold", border = "Bottom",
                                         borderStyle = getOption("openxlsx.borderStyle", "medium"),
                                         wrapText = FALSE,
                                         textRotation = 0
    )
    
    
    wb = createWorkbook(title = "MultiQuant Results rearranged")
    
    ### Sheet 1 - RT
    addWorksheet(wb, "RT")
    writeData(wb, "RT", Table_RT, 
              headerStyle = HeaderStyle)
    # style title 
    addStyle(wb, "RT", 
             rows = 1, cols = 1:3,
             style = HeaderStyle_horizontal)
    #freeze top row
    freezePane(wb, "RT", firstRow = TRUE)
    # widen some columns
    setColWidths(wb, "RT", cols = 2, widths = 40) 
    setColWidths(wb, "RT", cols = 3, widths = 30)
    setColWidths(wb, "RT", cols = 4, widths = 7)
    
    
    ### Sheet 2 - Signal/Noise
    addWorksheet(wb, "Signal_Noise")
    writeData(wb, "Signal_Noise", Table_SN, 
              headerStyle = HeaderStyle)# style title 
    addStyle(wb, "Signal_Noise", 
             rows = 1, cols = 1:3,
             style = HeaderStyle_horizontal)
    #freeze top row
    freezePane(wb, "Signal_Noise", firstRow = TRUE)
    # widen some columns
    setColWidths(wb, "Signal_Noise", cols = 2, widths = 40) 
    setColWidths(wb, "Signal_Noise", cols = 3, widths = 30)
    setColWidths(wb, "Signal_Noise", cols = 4, widths = 7)
    
    
    ### Sheet 3 - Height
    addWorksheet(wb, "Height")
    writeData(wb, "Height", Table_Height, 
              headerStyle = HeaderStyle)
    addStyle(wb, "Height", 
             rows = 1, cols = 1:3,
             style = HeaderStyle_horizontal)
    #freeze top row
    freezePane(wb, "Height", firstRow = TRUE)
    # widen some columns
    setColWidths(wb, "Height", cols = 2, widths = 40) 
    setColWidths(wb, "Height", cols = 3, widths = 30)
    setColWidths(wb, "Height", cols = 4, widths = 7)
    
    ### Sheet 4 - Area
    addWorksheet(wb, "Area")
    writeData(wb, "Area", Table_Area, 
              headerStyle = HeaderStyle)
    addStyle(wb, "Area", 
             rows = 1, cols = 1:3,
             style = HeaderStyle_horizontal)
    #freeze top row
    freezePane(wb, "Area", firstRow = TRUE)
    # widen some columns
    setColWidths(wb, "Area", cols = 2, widths = 40) 
    setColWidths(wb, "Area", cols = 3, widths = 30)
    setColWidths(wb, "Area", cols = 4, widths = 7)
    
    
    
    ### Sheet 5 - Width at 50%
    addWorksheet(wb, "Width at 50%")
    writeData(wb, "Width at 50%", Table_Width, 
              headerStyle = HeaderStyle)
    addStyle(wb, "Width at 50%", 
             rows = 1, cols = 1:3,
             style = HeaderStyle_horizontal)
    #freeze top row
    freezePane(wb, "Width at 50%", firstRow = TRUE)
    # widen some columns
    setColWidths(wb, "Width at 50%", cols = 2, widths = 40) 
    setColWidths(wb, "Width at 50%", cols = 3, widths = 30)
    setColWidths(wb, "Width at 50%", cols = 4, widths = 7)
    
    print("Done!")
    Results_Done(1)  ## To switch on the download button
    return(wb)
    
  })
  
  output$Done = reactive({
    if(Results_Done() == 1) return ("Done")  else return("")
  })
  
  outputOptions(output, "Done", suspendWhenHidden = FALSE)
  
  output$Results_File = downloadHandler(
    filename = "Results.xlsx",
    content = function(file) {
      saveWorkbook(Results(), file)
    } )
      

} # end of server

# Run the application 
shinyApp(ui = ui, server = server)
