import Foundation
import PDFKit
let pdf = PDFDocument(url:URL(fileURLWithPath:CommandLine.arguments[1]))!
let token = try! NSRegularExpression(pattern: "\\S+")
for i in [145,146,147,148,158,159,160,161,162] {
    let page = pdf.page(at:i-1)!
    let str = page.string!
    let s = str as NSString
    for hit in token.matches(in:str,range:NSRange(location:0,length:s.length)) {
        let r = page.characterBounds(at:hit.range.location)
        print(i,Double(r.minX),Double(r.minY),s.substring(with:hit.range))
    }
}
